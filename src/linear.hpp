#pragma once
#include <cstddef>
#include <functional>
#include <memory>
#include <string>
#include <vector>
#include "multigrid.hpp"

// Solves the large system of equations with AMGCL, on the graphics card if possible, else on the processor.
// The matrix has to stay in 64 bit: rounding it to 32 bit makes parts look much too stiff.
struct Matrix {
	std::vector<ptrdiff_t> ptr, col;
	std::vector<double> val;
	std::vector<double> coords; // position of every node, 3 per node = 1 per row
	size_t rows() const { return ptr.empty() ? 0 : ptr.size()-1; }
};
struct Cancelled {}; // thrown when "watch" returns false. No std::exception on purpose: nothing went wrong
class LinearSolver {
public:
	// Called often. preparing: 0..1, how much of the preparation is done. Else the error, compared with an empty solution: it falls
	// from about 1 to "wanted_error". Return false to stop: then Cancelled is thrown. After set_matrix was stopped a new matrix is needed,
	// after solve was stopped the matrix is still good.
	std::function<bool(bool preparing, double value)> watch;
	LinearSolver();
	~LinearSolver();
	void set_matrix(Matrix& matrix, bool gpu); // throws std::exception
	// The same without a matrix, for a grid of equal cells: 1/35 of the memory, and faster. Only if that doesn't settle, "assemble" has to make
	// the matrix, and the way above is used. "fill" has to stay until the next call of one of these.
	typedef std::function<void(Matrix&, const float* fill)> Assemble;
	void set_blocks(const Blocks& blocks, bool gpu, Assemble assemble);
	void replace_fill(const float* fill, bool thorough); // of the blocks. thorough: only if it already uses the matrix: set_matrix instead of replace_matrix
	bool product(const std::vector<float>& x, std::vector<float>& y) const; // y = matrix x. false: not without a matrix anymore, y is unchanged
	void replace_matrix(Matrix& matrix); // same shape, other values: much faster, but needs more steps the more they differ
	void solve(const std::vector<double>& rhs, std::vector<double>& x, int& iterations, double& error, double wanted_error=1e-6, int most_iterations=400); // starts from x if it has the right size
	bool on_gpu() const;
	std::string device() const;
private:
	struct Impl;
	std::unique_ptr<Impl> impl_;
};
