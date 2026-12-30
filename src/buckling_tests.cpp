// When do long thin parts fold sideways? Compared with textbook formulas.
#include "model.hpp"
#include "gcode.hpp"
#include <algorithm>
#include <cstdio>
#include <cstring>

using std::string;
bool buckling_tests(const string& only); // "": all

static bool failed;
static void check(bool ok, const string& what) { printf("  %s  %s\n", ok ? "ok    " : "FAILED", what.c_str()); fflush(stdout); failed |= !ok; }
static void near(const string& what, double value, double expected, double tolerance) {
	char b[300];
	snprintf(b, sizeof(b), "%s: %.4g, expected %.4g (%+.1f %%, allowed %.1f %%)", what.c_str(), value, expected, 100*(value/expected-1), 100*tolerance);
	check(std::fabs(value/expected-1)<=tolerance, b);
}
static const double pi = 3.14159265358979;

static void add_box(TriMesh& m, Vec3 a, Vec3 b, bool inside_out=false) {
	const Vec3 q[8] = {{a.x, a.y, a.z}, {b.x, a.y, a.z}, {b.x, b.y, a.z}, {a.x, b.y, a.z}, {a.x, a.y, b.z}, {b.x, a.y, b.z}, {b.x, b.y, b.z}, {a.x, b.y, b.z}};
	static const int f[12][3] = {{0,2,1},{0,3,2},{4,5,6},{4,6,7},{0,1,5},{0,5,4},{1,2,6},{1,6,5},{2,3,7},{2,7,6},{3,0,4},{3,4,7}};
	for(const auto& i : f) for(int k=0; k<3; k++) m.v.push_back(q[i[inside_out&&k ? 3-k : k]]);
}
struct Bar { // along x, held at the left end, a force on the right end
	std::shared_ptr<Model> model = std::make_shared<Model>();
	Part part;
	Analysis analysis;
	Bar(TriMesh m, Vec3 force) {
		model->mesh = std::move(m);
		model->mesh.normalize();
		part.mm = model->mesh.source_size;
		model->features = find_features(model->mesh, part.mm);
		const float x = part.mm*model->mesh.half.x;
		Patch a;
		a.kind = Patch::FACE;
		a.point = {-x, 0, 0};
		a.normal = {-1, 0, 0};
		part.anchors = {a};
		Force f;
		f.place = a;
		f.place.point = {x, 0, 0};
		f.place.normal = {1, 0, 0};
		f.newton = 10;
		f.aim(force);
		part.forces = {f};
		part.detail = 0;
		for(int i=0; i<material_count; i++) if(!strcmp(materials[i].name, "PLA")) part.material = materials[i];
	}
	static TriMesh solid(float x, float y, float z) { TriMesh m; add_box(m, {0, 0, 0}, {x, y, z}); return m; }
	Result run() {
		const Result r = analysis.run(model->straight().mesh, model->straight().features, in_file(part, *model));
		if(r.ok) printf("  [%zu unknowns, blocks of %.2f mm, %.1f s, of that folding %.1f s in %d steps, %s]\n", r.unknowns, r.cell.x, r.seconds, r.fold_seconds, r.fold_steps, r.device.c_str());
		else check(false, r.error);
		return r;
	}
};
static double euler(double E, double L, double wide, double thin) { return pi*pi*E*wide*thin*thin*thin/12/(4*L*L); } // one end free

static void column() {
	const Vec3 push = {-1, 0, 0};
	Bar b(Bar::solid(200, 5, 5), push);
	const double E=b.part.material.stiffness, Ez=b.part.material.stiffness_z, P=euler(E, 200, 5, 5);
	const Result r = b.run();
	near("200 x 5 x 5 mm, layers along it, N", 10*r.folds_ideal, P, 0.01);
	check(r.folds_first&&r.folds<r.folds_ideal&&r.limit()==r.folds, "folds before anything breaks");
	check(r.fold_at.x>98&&r.fold.size()==r.move.size(), "bows out most at the free end");
	const auto shown = r.folded(5);
	check(shown&&std::fabs(shown->bend-5)<1e-4f&&shown->weak.size()==1, "shape for the view");
	b.part.forces[0].newton = 30;
	near("three times the force: a third of the factor", 30*b.run().folds_ideal, P, 0.01);
	b.part.forces[0].aim({1, 0, 0});
	const Result pulled = b.run();
	check(pulled.fold_checked&&pulled.folds_ideal==0&&!pulled.folds_first&&pulled.limit()==pulled.damage(), "pulled the other way it never folds");
	b.part.forces[0].aim(push);
	b.part.layers = {1, 0, 0};
	near("layers across it", 10*3*b.run().folds_ideal, euler(Ez, 200, 5, 5), 0.01);
	b.part.layers = {0, 0, 1};
	b.part.gpu = false;
	near("the processor gets the same", 30*b.run().folds_ideal, 10*r.folds_ideal, 0.001);
}
static void sizes() {
	Bar a(Bar::solid(100, 5, 5), {-1, 0, 0});
	const double E = a.part.material.stiffness;
	near("half as long: four times as much", 10*a.run().folds_ideal, euler(E, 100, 5, 5), 0.01);
	a.part.detail = 1;
	near("the same with finer blocks", 10*a.run().folds_ideal, euler(E, 100, 5, 5), 0.01);
}
static void sections() {
	Bar y(Bar::solid(150, 4, 12), {-1, 0, 0}), z(Bar::solid(150, 12, 4), {-1, 0, 0});
	const double E = y.part.material.stiffness;
	Result r = y.run();
	near("4 x 12 mm", 10*r.folds_ideal, euler(E, 150, 12, 4), 0.01);
	auto end = [&](const Result& q) { Vec3 m; float u; const auto s = q.folded(1); s->at({75, 0, 0}, m, u); return m; };
	check(std::fabs(end(r).y)>0.99f*length(end(r)), "over its thin side");
	r = z.run();
	near("12 x 4 mm", 10*r.folds_ideal, euler(E, 150, 12, 4), 0.01);
	check(std::fabs(end(r).z)>0.99f*length(end(r)), "over its thin side");
	z.model = turned(z.model, {30, -50, 20}); // with its anchors and forces
	const Frame g = z.model->frame(z.part.mm/z.model->file->mesh.source_size*z.model->mesh.source_size);
	z.part.mm *= z.model->mesh.source_size/z.model->file->mesh.source_size;
	for(Patch* p : {&z.part.anchors[0], &z.part.forces[0].place}) { p->point = g(p->point); p->normal = g.direction(p->normal); }
	z.part.forces[0].aim(g.direction({-1, 0, 0}));
	const Result t = z.run();
	near("turned model", t.folds_ideal, r.folds_ideal, 0.001);
	check(length(t.fold_at-g(r.fold_at))<0.5f, "turned model: bows out at the same place");
}
static void inside() { // not simply solid
	const Vec3 push = {-1, 0, 0};
	Bar b(Bar::solid(200, 5, 5), push);
	const Material& m = b.part.material;
	const double E=m.stiffness, Ez=m.stiffness_z, v=0.35, C=std::cos(pi/4), S=C;
	b.part.layers = {(float)C, 0, (float)S};
	const double soft = std::pow(C, 4)/Ez+std::pow(S, 4)/E+C*C*S*S*(2*(1+v)/Ez-2*v/E); // stretch per stress along x
	near("layers tilted by 45 degrees", 10*b.run().folds_ideal, euler(1/soft, 200, 5, 5), 0.02);
	Bar i(Bar::solid(300, 20, 20), push);
	i.part.infill = 0.2f;
	i.part.wall = 2;
	const InfillRule rule = infill_rule(PATTERN_GRID, 0.2);
	const double inner = 1/(0.5*(1-rule.nu)/rule.E+0.25/rule.G); // its lines are at 45 degrees to the bar
	near("20 % infill and 2 mm walls", 10*i.run().folds_ideal, euler(E, 300, 20, 20)-(1-inner)*euler(E, 300, 16, 16), 0.04);
	auto g = std::make_shared<GCode>(); // the real lines of a full column, 5 x 5 mm
	for(int l=0; l<25; l++) for(int y=0; y<10; y++) g->beads.push_back({{0, 0.25f+0.5f*y, 0.1f+0.2f*l}, {150, 0.25f+0.5f*y, 0.1f+0.2f*l}, 0.5f+0.2146f*0.2f, 0.2f, y==0||y==9 ? Bead::OUTER_WALL : Bead::SOLID});
	g->layer = 0.2f;
	g->line = 0.5f;
	Bar p(Bar::solid(150, 5, 5), push);
	p.part.printed = g;
	near("the lines of a G-code", 10*p.run().folds_ideal, euler(E, 150, 5, 5), 0.02);
}
static void stopped() {
	Bar b(Bar::solid(200, 5, 5), {-1, 0, 0});
	const Result r = b.run();
	int times = 0;
	const Result c = b.analysis.run(b.model->mesh, b.model->features, b.part, [&](Stage s, float) { return s!=FOLDING||++times<8; });
	check(c.cancelled&&!c.ok, "stops while it looks for the shape");
	near("and the next one is right", b.run().folds_ideal, r.folds_ideal, 1e-4);
	float last=0;
	bool falls=false;
	b.analysis.run(b.model->mesh, b.model->features, b.part, [&](Stage s, float share) { if(s==FOLDING) { falls |= share<last; last = share; } return true; });
	check(!falls&&last>0.5f&&last<1, "progress never falls");
	const Stretch s = b.analysis.stretch(b.model->mesh, b.model->features, b.part, [](const Stretch&) { return false; });
	near("the break test knows it as well", s.folds, r.folds, 1e-3);
	b.part.folding = false;
	const Result off = b.run();
	check(off.ok&&!off.fold_checked&&off.folds==0&&off.fold.empty(), "can be switched off");
}
static void short_parts() {
	Bar a(Bar::solid(20, 10, 10), {-1, 0, 0});
	const Result r = a.run();
	check(r.fold_checked&&!r.folds_first&&r.limit()==r.damage(), "a thick short block breaks first");
	Bar b(Bar::solid(60, 10, 10), {0, 0, -1});
	const Result q = b.run();
	check(q.fold_checked&&!q.folds_first, "a thick bar that is bent breaks first");
	near("rule for real parts, slender", real_folding(1, 100), 0.877, 1e-4);
	near("rule for real parts, both at once", real_folding(100, 100), 65.8, 1e-4);
	check(real_folding(1e6f, 100)>99.9f, "rule for real parts, very thick");
}
static void tipping() { // tall and thin, force down at the end: turns over sideways (Timoshenko and Gere, Theory of Elastic Stability)
	const double t=2, h=20, E=2500, G=E/2.7, I=h*t*t*t/12, J=h*t*t*t/3*(1-0.63*t/h);
	double more[2]; // than the formula, which lets the held end warp. That is only an effect of the end: half as much for twice the length
	for(int i=0; i<2; i++) {
		const double L = i ? 400 : 200;
		Bar b(Bar::solid(L, t, h), {0, 0, -1});
		b.part.material = {"test", (float)E, (float)E, 50, 50, 0.1f, 0.1f, 1, false};
		const Result r = b.run();
		if(!r.ok||r.fold.empty()) { check(false, "finds the shape"); return; }
		const double P = 4.013*std::sqrt(E*I*G*J)/(L*L);
		more[i] = 10*r.folds_ideal/P-1;
		printf("  %.0f mm long: %.4g N, formula %.4g N (%+.1f %%)\n", L, 10*r.folds_ideal, P, 100*more[i]);
		Vec3 m;
		float u;
		r.folded(1)->at({(float)L/2, 0, 0}, m, u);
		check(std::fabs(m.y)>5*std::fabs(m.z), "sideways, not down");
	}
	check(more[0]>0&&more[1]>0&&more[1]<0.75*more[0], "closer to the formula when longer");
	near("tall thin arm tips over sideways, without the effect of the held end", 1+2*more[1]-more[0], 1, 0.02);
}
static void walls() {
	const float a=20, t=0.8f, L=60;
	const double E = 2500, wide = euler(E, L, 100, 1.5);
	Bar plate(Bar::solid(L, 100, 1.5f), {-1, 0, 0});
	plate.part.material = {"test", (float)E, (float)E, 50, 50, 0.1f, 0.1f, 1, false};
	const double p = 10*plate.run().folds_ideal; // wide: it can't get narrower, up to 1/(1-0.35^2) = 1.14 x as stiff
	check(p>1.02*wide&&p<1.15*wide, "wide plate: between a narrow strip and one without sideways stretch");
	TriMesh m; // square tube with closed ends: its thin walls get dents, long before the whole tube bows out
	add_box(m, {0, 0, 0}, {L, a, a});
	add_box(m, {3, t, t}, {L-3, a-t, a-t}, true);
	Bar tube(std::move(m), {-1, 0, 0});
	tube.part.material = plate.part.material;
	tube.part.detail = 1;
	const Result r = tube.run();
	const double b=a-t, stress=4*pi*pi*E/(12*(1-0.35*0.35))*(t/b)*(t/b); // plate held at all sides
	near("walls of a square tube get dents, N", 10*r.folds_ideal, stress*4*b*t, 0.08); // the closed ends hold a bit more
}

bool buckling_tests(const string& only) {
	static const struct { const char* name; void (*run)(); } all[] = {{"column", column}, {"sizes", sizes}, {"sections", sections}, {"inside", inside}, {"stopped", stopped}, {"short", short_parts}, {"tipping", tipping}, {"walls", walls}};
	failed = false;
	bool found = false;
	for(const auto& t : all) if(only.empty()||only==t.name) { found = true; printf(" %s\n", t.name); t.run(); }
	return found&&!failed;
}
