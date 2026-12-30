#include "linear.hpp"
#include <vexcl/vexcl.hpp>
#include <amgcl/backend/vexcl.hpp>
#include <amgcl/backend/builtin.hpp>
#include <amgcl/adapter/crs_tuple.hpp>
#include <amgcl/make_solver.hpp>
#include <amgcl/amg.hpp>
#include <amgcl/coarsening/smoothed_aggregation.hpp>
#include <amgcl/coarsening/rigid_body_modes.hpp>
#include <amgcl/relaxation/chebyshev.hpp>
#include <amgcl/solver/cg.hpp>
#include <stdexcept>
#include <thread>

// AMGCL has no way to look into it while it works, so its two replaceable parts report to the solver that runs in this thread.
static thread_local const std::function<bool(bool, double)>* watching = nullptr;
static thread_local double right_side = -1; // its length squared
struct Watching { // for as long as this exists
	explicit Watching(const std::function<bool(bool, double)>& f) { watching = f ? &f : nullptr; right_side = -1; }
	~Watching() { watching = nullptr; }
};
static void report(bool preparing, double value) { if(watching&&!(*watching)(preparing, value)) throw Cancelled(); }

struct WatchedProduct { // of two vectors. The solver takes the length of the right side first, then that of the error after every step
	template<class Vec1, class Vec2> auto operator()(const Vec1& x, const Vec2& y) const {
		const auto v = amgcl::backend::inner_product(x, y);
		if((const void*)&x==(const void*)&y) {
			if(right_side<0) right_side = v;
			else if(right_side>0) report(false, std::sqrt(v/right_side));
		}
		return v;
	}
};
template<class Backend> struct WatchedCoarsening : amgcl::coarsening::smoothed_aggregation<Backend> { // makes the coarser and coarser grids
	typedef amgcl::coarsening::smoothed_aggregation<Backend> Base;
	WatchedCoarsening(const typename Base::params& prm = typename Base::params()) : Base(prm) {}
	double first = 0, done = 0; // the work is about proportional to the size of a grid
	template<class M> auto transfer_operators(const M& a) {
		if(first==0) first = (double)amgcl::backend::nonzeros(a);
		report(true, 0.1+0.8*done);
		auto r = Base::transfer_operators(a);
		done += 0.3*(1-done);
		report(true, 0.1+0.8*done);
		return r;
	}
	template<class M> std::shared_ptr<M> coarse_operator(const M& a, const M& p, const M& r) const {
		auto q = Base::coarse_operator(a, p, r);
		const_cast<WatchedCoarsening*>(this)->done = std::max(done, 1-(double)amgcl::backend::nonzeros(*q)/first);
		report(true, 0.1+0.8*done);
		return q;
	}
};

template<class Backend64, class Backend32> struct Amg { // 64 bit solver with a 32 bit helper
	typedef amgcl::make_solver<amgcl::amg<Backend32, WatchedCoarsening, amgcl::relaxation::chebyshev>, amgcl::solver::cg<Backend64, WatchedProduct>> Solver;
	std::shared_ptr<typename Backend64::matrix> matrix;
	std::unique_ptr<Solver> solver;
	void build(const Matrix& m, const typename Backend64::params& bp) {
		const size_t n = m.rows();
		typename Solver::params prm;
		prm.solver.tol = 1e-6;
		prm.solver.maxiter = 400;
		prm.precond.coarsening.aggr.eps_strong = 0;
		prm.precond.coarsening.aggr.block_size = 3;
		prm.precond.coarsening.nullspace.cols = amgcl::coarsening::rigid_body_modes(3, m.coords, prm.precond.coarsening.nullspace.B);
		const auto a = std::tie(n, m.ptr, m.col, m.val);
		solver = std::make_unique<Solver>(a, prm, bp);
		replace(m, bp);
	}
	void replace(const Matrix& m, const typename Backend64::params& bp) {
		const size_t n = m.rows();
		matrix.reset();
		matrix = Backend64::copy_matrix(std::make_shared<amgcl::backend::crs<double>>(std::tie(n, m.ptr, m.col, m.val)), bp);
	}
};
typedef Amg<amgcl::backend::builtin<double>, amgcl::backend::builtin<float>> Cpu;
typedef Amg<amgcl::backend::vexcl<double>, amgcl::backend::vexcl<float>> Gpu;

struct LinearSolver::Impl {
	std::unique_ptr<vex::Context> context;
	std::unique_ptr<Cpu> cpu;
	std::unique_ptr<Gpu> gpu;
	Multigrid grid; // used instead of the two above
	Assemble assemble;
	const float* fill = nullptr;
	bool want_gpu=false, fell_back=false;
	std::string name;
	bool looked = false;
	bool broken = false; // after an error VexCL keeps half prepared kernels, and nothing would work anymore
	void start_over() {
		gpu.reset();
		if(context) vex::purge_caches(context->queue());
		context.reset();
		looked = broken = false;
	}
};
LinearSolver::LinearSolver() : impl_(new Impl) {}
LinearSolver::~LinearSolver() { impl_->gpu.reset(); }
bool LinearSolver::on_gpu() const { return impl_->grid.ready() ? impl_->grid.on_gpu() : (bool)impl_->gpu; }
std::string LinearSolver::device() const {
	if(impl_->grid.ready()) return impl_->grid.device();
	return (on_gpu() ? impl_->name : "processor")+(impl_->fell_back ? ", with the whole matrix" : "");
}

void LinearSolver::set_matrix(Matrix& m, bool want_gpu) {
	Impl& s = *impl_;
	const Watching w(watch);
	s.cpu.reset();
	s.gpu.reset();
	s.grid.clear();
	if(s.broken) s.start_over();
	if(want_gpu) try {
		if(!s.looked) {
			s.looked = true;
			auto real_card = [](const vex::backend::device& d) { return !d.getInfo<CL_DEVICE_HOST_UNIFIED_MEMORY>(); }; // not the slow one inside of the processor
			s.context = std::make_unique<vex::Context>(vex::Filter::GPU&&vex::Filter::DoublePrecision&&real_card&&vex::Filter::Count(1));
			if(*s.context) s.name = s.context->device(0).getInfo<CL_DEVICE_NAME>().c_str();
		}
		if(s.context&&*s.context) {
			// measured: 4.4 kB per row while solving
			if(4500.0*m.rows()<0.97*(double)s.context->device(0).getInfo<CL_DEVICE_GLOBAL_MEM_SIZE>()) {
				auto g = std::make_unique<Gpu>();
				Gpu::Solver::backend_params bp;
				bp.q = *s.context;
				g->build(m, bp);
				s.context->finish();
				s.gpu = std::move(g);
				return;
			}
		}
	} catch(const cl::Error& e) { fprintf(stderr, "Graphics card not usable (%s, %d), using the processor.\n", e.what(), e.err()); s.broken = true; }
	catch(const std::exception& e) { fprintf(stderr, "Graphics card not usable (%s), using the processor.\n", e.what()); s.broken = true; }
	s.cpu = std::make_unique<Cpu>();
	s.cpu->build(m, {});
}

void LinearSolver::set_blocks(const Blocks& blocks, bool gpu, Assemble assemble) {
	Impl& s = *impl_;
	s.cpu.reset();
	s.gpu.reset();
	s.assemble = std::move(assemble);
	s.fill = blocks.fill;
	s.want_gpu = gpu;
	s.fell_back = false;
	s.grid.watch = [this](bool preparing, double v) { return !watch||watch(preparing, v); };
	s.grid.prepare(blocks, gpu);
}
void LinearSolver::replace_fill(const float* fill, bool thorough) {
	Impl& s = *impl_;
	s.fill = fill;
	if(s.grid.ready()) { s.grid.refill(fill); return; }
	Matrix m;
	s.assemble(m, fill);
	if(thorough) set_matrix(m, s.want_gpu);
	else replace_matrix(m);
}
bool LinearSolver::product(const std::vector<float>& x, std::vector<float>& y) const {
	if(!impl_->grid.ready()) return false;
	impl_->grid.product(x, y);
	return true;
}
void LinearSolver::replace_matrix(Matrix& m) {
	Impl& s = *impl_;
	if(s.gpu) try {
		Gpu::Solver::backend_params bp;
		bp.q = *s.context;
		s.gpu->replace(m, bp);
	} catch(const cl::Error& e) { s.broken = true; throw std::runtime_error(std::string("The graphics card failed: ")+e.what()); }
	else s.cpu->replace(m, {});
}

void LinearSolver::solve(const std::vector<double>& rhs, std::vector<double>& x, int& iterations, double& error, double wanted, int most) {
	Impl& s = *impl_;
	if(s.grid.ready()) {
		s.grid.solve(rhs, x, iterations, error, wanted, most);
		const bool stuck = error>wanted&&(iterations<most||most>=400);
		if(!stuck||rhs.size()>3000000) return; // the matrix would need more than 13 GB
		fprintf(stderr, "The solver without a matrix didn't settle (error %.2g after %d steps), trying with the whole matrix.\n", error, iterations);
		Matrix m;
		s.assemble(m, s.fill);
		s.fell_back = true;
		set_matrix(m, s.want_gpu);
	}
	if(s.gpu) { auto& p = s.gpu->solver->solver().prm; p.tol = wanted; p.maxiter = most; }
	else { auto& p = s.cpu->solver->solver().prm; p.tol = wanted; p.maxiter = most; }
	size_t n = 0;
	const Watching w(watch);
	if(s.gpu) try {
		vex::vector<double> b(*s.context, rhs), r(*s.context, rhs.size());
		if(x.size()==rhs.size()) vex::copy(x, r);
		else r = 0;
		std::tie(n, error) = (*s.gpu->solver)(*s.gpu->matrix, b, r);
		x.resize(rhs.size());
		vex::copy(r, x);
	} catch(const cl::Error& e) { s.broken = true; throw std::runtime_error(std::string("The graphics card failed: ")+e.what()); }
	else {
		if(x.size()!=rhs.size()) x.assign(rhs.size(), 0.0);
		std::tie(n, error) = (*s.cpu->solver)(*s.cpu->matrix, rhs, x);
	}
	iterations = (int)n;
}
