#include "tests.hpp"
#include "model.hpp"
#include "setup.hpp"
#include "peaks.hpp"
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <unistd.h>
#include <cmath>
#include <cstdio>
#include <functional>

using std::string;
static bool failed;
typedef std::chrono::steady_clock Clock;
static void check(bool ok, const char* what) { printf("  %s  %s\n", ok ? "ok    " : "FAILED", what); fflush(stdout); failed |= !ok; }
static void near(const char* what, double value, double expected, double tolerance) {
	char b[200];
	snprintf(b, sizeof(b), "%s: %.4g, expected %.4g (%+.1f %%, allowed %.0f %%)", what, value, expected, 100*(value/expected-1), 100*tolerance);
	check(std::fabs(value/expected-1)<=tolerance, b);
}
static Patch face(Vec3 p, Vec3 n) { Patch a; a.kind = Patch::FACE; a.point = p; a.normal = n; return a; }
static Patch spot(Vec3 p, Vec3 n, float r) { Patch a; a.point = p; a.normal = n; a.radius = r; return a; }

struct Case {
	TriMesh mesh;
	Features f;
	Part part;
	Analysis analysis;
	Case(Shape s) : mesh(make_shape(s)) { part.folding = false; part.mm = mesh.source_size; f = find_features(mesh, part.mm); }
	Result run() {
		Result r = analysis.run(mesh, f, part);
		if(r.ok) printf("  [%zu cells of %.2f mm, %zu unknowns, %d steps, %.1f s, %s]\n", r.cells, r.cell.x, r.unknowns, r.iterations, r.seconds, r.device.c_str());
		else printf("  [%s]\n", r.error.c_str());
		if(!r.warning.empty()) printf("  [%s]\n", r.warning.c_str());
		return r;
	}
	void bend(float newton) { // clamped at the left end, force down at the right end
		part.anchors = {face({-50, 0, 0}, {-1, 0, 0})};
		part.forces.assign(1, Force());
		part.forces[0].place = face({50, 0, 0}, {1, 0, 0});
		part.forces[0].newton = newton;
	}
};
static float usage_at(const Result& r, Vec3 p) { Vec3 m; float u=0; r.at(p, m, u); return u; }

static void beam() { // 100 x 10 x 10 mm
	for(int axis=0; axis<3; axis++) {
		Case c(SHAPE_BEAM);
		c.bend(20);
		c.part.layers = {axis==0 ? 1.0f : 0, axis==1 ? 1.0f : 0, axis==2 ? 1.0f : 0};
		const Result r = c.run();
		const Material& m = c.part.material;
		const double E=axis==0 ? m.stiffness_z : m.stiffness, G=0.5*(axis==1 ? m.stiffness : m.stiffness_z)/1.35, I=10000/12.0;
		near("bending", r.bend, 20*1e6/(3*E*I)+20*100/(5/6.0*G*100), 0.025);
		const double stress = 20*50*5/I; // on top, in the middle
		near("load on the top side", usage_at(r, {0, 0, 5}), stress/(axis==0 ? m.strength_z : m.strength), 0.03);
		check(r.ok&&r.weak[0].p.x<-40, "breaks next to the anchor");
		check(r.ok&&r.weak[0].layers==(axis==0), axis==0 ? "standing print splits between layers" : "lying print breaks through the plastic");
		if(axis==0) near("weight", r.grams, 10*m.density, 0.01);
	}
}
static void metal() {
	Case c(SHAPE_BEAM);
	c.bend(100);
	c.part.material = materials[material_count-1];
	const Result r = c.run();
	near("steel bends", r.bend, 100*1e6/(3*210000*(10000/12.0)), 0.03);
}
static void hole() { // plate 100 x 40 x 4 with a 12 mm hole, pulled lengthwise
	Case c(SHAPE_PLATE);
	c.part.anchors = {face({-50, 0, 0}, {-1, 0, 0})};
	c.part.forces.assign(1, Force());
	c.part.forces[0].place = face({50, 0, 0}, {1, 0, 0});
	c.part.forces[0].turn = c.part.forces[0].tilt = 0;
	c.part.forces[0].newton = 500;
	const Material iso = {"", 2500, 2500, 35, 35, 0.1f, 0.1f, 1.2f, false};
	c.part.material = iso;
	c.part.detail = 2;
	const Result r = c.run();
	// Heywood: factor on the net section = 2+(1-d/W)^3
	near("stress at the edge of the hole", r.ok ? r.weak[0].usage*35 : 0, (2+std::pow(1-12/40.0, 3))*500/(28*4), 0.15);
	check(r.ok&&std::fabs(r.weak[0].p.x)<3&&std::fabs(std::fabs(r.weak[0].p.y)-6)<1.5, "breaks at the side of the hole");
	check(r.ok&&r.peak==PEAK_REAL, "the edge of a round hole is a real weak spot");
}
static void box(TriMesh& m, Vec3 a, Vec3 b) { // all six sides
	const Vec3 p[8] = {{a.x, a.y, a.z}, {b.x, a.y, a.z}, {b.x, b.y, a.z}, {a.x, b.y, a.z}, {a.x, a.y, b.z}, {b.x, a.y, b.z}, {b.x, b.y, b.z}, {a.x, b.y, b.z}};
	const int side[6][4] = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}};
	for(const auto& s : side) for(int t : {0, 1}) { m.v.push_back(p[s[0]]); m.v.push_back(p[s[t+1]]); m.v.push_back(p[s[t+2]]); }
}
static void peaks() { // which weak spots are only as bad as they look because of a perfectly sharp corner or a perfectly stiff anchor?
	float far;
	TriMesh step; // a block on a plate, with a small step like that of a layer next to it
	box(step, {-20, -20, -5}, {20, 20, 0});
	box(step, {-5, -20, 0}, {5, 20, 10});
	box(step, {5, -20, 0}, {15, 20, 0.2f});
	const SharpCorners c(step, 1, 0.4f, 2);
	const float turn = c.at({-5.3f, 0, 0.4f}, 1, far);
	check(std::fabs(turn-90)<0.1f&&far<0.45f, "finds the corner between block and plate");
	check(c.at({-8, 0, 0}, 1, far)==0&&c.at({-20, 0, -5}, 2, far)==0&&c.at({-5, 0, 10}, 2, far)==0, "but none on a flat side or at outer edges");
	check(c.at({15, 0, 0.1f}, 1, far)==0, "a step of one layer isn't one");
	TriMesh inside; // the block sticks into the plate, as in many files: their triangles have no corner in common
	box(inside, {-20, -20, -5}, {20, 20, 0});
	box(inside, {-5, -18, -3}, {5, 18, 10});
	check(std::fabs(SharpCorners(inside, 1, 0.4f, 2).at({-5.3f, 0, 0.4f}, 1, far)-90)<0.1f, "also between bodies that only stick into each other");
	for(const float radius : {0.1f, 1.5f}) {
		TriMesh round; // an inner corner with a rounding, in 10 pieces
		const Vec3 m = {radius, 0, radius};
		auto wall = [&](Vec3 a, Vec3 b) { const Vec3 y={0, 10, 0}; for(const Vec3& p : {a-y, b+y, a+y, a-y, b-y, b+y}) round.v.push_back(p); };
		auto on = [&](int i) { const float t = (float)M_PI/2*i/10; return m+Vec3{-radius*std::cos(t), 0, -radius*std::sin(t)}; };
		wall({0, 0, 10}, on(0));
		for(int i=0; i<10; i++) wall(on(i), on(i+1));
		wall(on(10), {10, 0, 0});
		const float t = SharpCorners(round, 1, 0.4f, 2).at(on(5), 2, far);
		check(radius<1 ? t>80 : t==0, radius<1 ? "a rounding of 0.1 mm still counts as sharp" : "one of 1.5 mm doesn't");
	}
	float power=0, steps=0; // theory: sin(p w) = -p sin(w), w: angle of the material
	for(int turn=40; turn<=180; turn+=10) { const double w=(180+turn)*M_PI/180, p=1-corner_power((float)turn); power = std::max(power, (float)std::fabs(std::sin(p*w)+p*std::sin(w))); steps++; }
	check(steps==15&&power<0.03f, "how fast the stress grows in a corner fits theory");
	Case held(SHAPE_BEAM); // held only at a small spot in the middle of its top side
	held.bend(20);
	held.part.detail = 0;
	held.part.anchors = {spot({0, 0, 5}, {0, 0, 1}, 3)};
	const Result r = held.run();
	check(r.ok&&r.peak==PEAK_ANCHOR&&r.away.usage>0&&r.away.usage<0.85f*r.weak[0].usage, "a small anchor makes a peak at its edge");
	if(r.ok) printf("    at the anchor %.0f N, away from it %.0f N, at %.1f %.1f %.1f\n", 20/r.weak[0].usage, 20/r.away.usage, r.away.p.x, r.away.p.y, r.away.p.z);
	Case steel(SHAPE_BRACKET);
	steel.part.material = materials[material_count-1];
	steel.bend(20);
	steel.part.detail = 0;
	steel.part.anchors.clear();
	for(const auto& hole : steel.f.holes) { Patch a; a.kind = Patch::HOLE; a.point = steel.part.mm*hole.center; a.normal = hole.axis; steel.part.anchors.push_back(a); }
	const Vec3 h = steel.part.mm*steel.mesh.half;
	steel.part.forces[0].place = spot({h.x-8, 0, -h.z+6}, {0, 0, 1}, 5);
	const Result s = steel.run();
	check(s.ok&&s.peak==PEAK_CORNER&&s.spot==0.45f&&s.coarse, "metal: sharp corner, too");
}
static void infill() {
	Case c(SHAPE_BEAM);
	c.bend(20);
	const Result solid = c.run();
	c.part.infill = 0.2f;
	c.part.wall = 1.2f;
	const Result r = c.run();
	const InfillRule i = infill_rule(PATTERN_GRID, 0.2);
	const double k=1/(0.5*(1-i.nu)/i.E+0.25/i.G), inner=std::pow(7.6, 4), I=(1e4-inner)/12+k*inner/12;
	near("softer than solid", r.bend/solid.bend, 1e4/12/I, 0.05);
	near("weight", r.grams, c.part.material.density*(10-7.6*7.6*0.1*0.8), 0.04);
}
static void same_result() { // graphics card and processor, and scaling of forces without a new matrix
	Case a(SHAPE_BRACKET), b(SHAPE_BRACKET);
	for(Case* c : {&a, &b}) {
		c->part.detail = 0;
		c->bend(30);
		c->part.anchors = {face({-c->part.mm*c->mesh.half.x, 0, 10}, {-1, 0, 0})};
		c->part.forces[0].place = spot({30, 0, -22}, {0, 0, 1}, 5);
	}
	b.part.gpu = false;
	const Result x=a.run(), y=b.run();
	near("processor and graphics card agree on bending", x.bend, y.bend, 0.001);
	near("and on the breaking load", x.ok&&y.ok ? x.weak[0].usage : 0, y.ok ? y.weak[0].usage : 1, 0.002);
	a.part.forces[0].newton *= 2;
	const Result z = a.run();
	near("twice the force", z.bend, 2*x.bend, 0.001);
	check(z.seconds<x.seconds, "a new force is faster than a new part");
}
static void features() {
	Case c(SHAPE_BRACKET);
	check(c.f.holes.size()==2, "finds the two screw holes of the bracket");
	bool good = c.f.holes.size()==2;
	for(const auto& h : c.f.holes) good = good&&std::fabs(h.radius*c.part.mm-2.25f)<0.05f&&std::fabs(std::fabs(h.center.y*c.part.mm)-12.5f)<0.1f;
	check(good, "right size and place");
	Patch a;
	a.kind = Patch::HOLE;
	if(good) a.point = c.part.mm*c.f.holes[0].center;
	double area = 0;
	for(const auto& t : cover(c.mesh, c.f, c.part.mm, a, 0.5f)) area += 0.5*length(cross(t.p[1]-t.p[0], t.p[2]-t.p[0]));
	near("wall of the hole", area, 2*3.14159*2.25*5, 0.02);
	area = 0;
	for(const auto& t : cover(c.mesh, c.f, c.part.mm, spot({20, 12, -19}, {0, 0, 1}, 6), 0.5f)) area += 0.5*length(cross(t.p[1]-t.p[0], t.p[2]-t.p[0]));
	check(area==0||std::fabs(area/(3.14159*36)-1)<0.15, "round spot");
	for(Shape s : {SHAPE_BEAM, SHAPE_HOOK}) check(Case(s).f.holes.empty(), "no holes where there are none");
	check(Case(SHAPE_PLATE).f.holes.size()==1, "one hole in the plate");
}
static void mistakes() {
	Case c(SHAPE_BEAM);
	c.part.detail = 0;
	check(!c.run().ok, "no anchor");
	c.bend(10);
	c.part.forces[0].place = c.part.anchors[0];
	check(!c.run().ok, "force on the anchor");
	c.bend(10);
	c.part.forces.clear();
	check(!c.run().ok, "no force");
	c.bend(0);
	check(!c.run().ok, "force of zero");
	c.bend(10);
	TriMesh two = c.mesh; // a second beam that touches nothing
	for(Vec3 p : c.mesh.v) two.v.push_back(p+Vec3{0, 0, 0.5f});
	two.normalize();
	c.mesh = two;
	c.part.mm = 100;
	c.f = find_features(c.mesh, 100);
	c.part.anchors = {face({-50, 0, -25}, {-1, 0, 0})};
	c.part.forces[0].place = face({50, 0, -25}, {1, 0, 0});
	const Result r = c.run();
	check(r.ok&&!r.warning.empty(), "warns about loose pieces");
	c.part.forces[0].place = face({50, 0, 25}, {1, 0, 0});
	check(!c.run().ok, "force on the loose piece");
}
static Stretch pull_apart(Case& c) {
	const Stretch s = c.analysis.stretch(c.mesh, c.f, c.part, [](const Stretch&) { return true; });
	const float N = c.part.forces[0].newton;
	if(!s.error.empty()) printf("  [%s]\n", s.error.c_str());
	printf("  [%s: %zu steps, gives at %.0f N / %.2f mm, peak %.0f N / %.2f mm, first crack at %.2f mm (%s), %s]\n", c.part.material.name, s.steps.size(), N*s.give_load, s.give_move, N*s.peak_load, s.peak_move, s.crack_move, s.layers ? "layers" : "plastic", s.snapped ? "snaps" : "doesn't snap");
	return s;
}
static void curve() { // the material itself
	for(int i=0; i<material_count; i++) {
		const Material& m = materials[i];
		float top = 0;
		for(int k=0; k<=1000; k++) top = std::max(top, stress_at(m, false, m.stretch*k/1000));
		if(std::fabs(top/m.strength-1)>0.01||stress_at(m, false, m.stretch*1.01f)!=0) check(false, m.name);
	}
	check(true, "every material reaches its strength and breaks at its stretch");
}
// straight pull on a 10 x 10 mm bar: strength x area
static void pull() {
	Case c(SHAPE_BEAM);
	c.bend(500);
	c.part.forces[0].turn = c.part.forces[0].tilt = 0;
	const Stretch s = pull_apart(c);
	near("pulled along the layers", 500*s.peak_load, 3500, 0.05);
	check(s.snapped&&!s.layers&&s.crack_move>4&&s.crack_move<13, "PLA stretches before it snaps");
}
static void split() {
	Case c(SHAPE_BEAM);
	c.bend(500);
	c.part.forces[0].turn = c.part.forces[0].tilt = 0;
	c.part.layers = {1, 0, 0};
	const Stretch s = pull_apart(c);
	near("pulled across the layers", 500*s.peak_load, 3100, 0.05);
	check(s.snapped&&s.layers&&s.crack_move<7, "layers split earlier than the plastic");
}
static void tear() { // a notched part must not break earlier just because the blocks are smaller
	double load[2];
	for(int d=0; d<2; d++) {
		Case c(SHAPE_PLATE);
		c.part.mm = 25;
		c.part.tear_detail = d;
		c.part.material.stretch = c.part.material.stretch_z = 0.02f; // brittle: it breaks where the peak is
		c.bend(100);
		c.part.anchors[0].point.x = -12.5f;
		c.part.forces[0].place.point.x = 12.5f;
		c.part.forces[0].turn = c.part.forces[0].tilt = 0;
		load[d] = pull_apart(c).peak_load;
	}
	near("breaking load with finer blocks", load[1], load[0], 0.03); // without the averaging it is 5 % less
	for(int i=0; i<material_count; i++) if(materials[i].printed) { const float w = weak_layers(materials[i]); if(!(w>0&&w<materials[i].strength_z)) check(false, materials[i].name); }
	check(true, "bad layers are weaker than good ones in every material");
}
static void push() { // the same bar pushed: layers that are pressed together don't split
	Case c(SHAPE_BEAM);
	c.bend(500);
	c.part.forces[0].turn = 180;
	c.part.forces[0].tilt = 0;
	c.part.layers = {1, 0, 0};
	const Stretch s = pull_apart(c);
	near("pushed across the layers", 500*s.peak_load, 3500, 0.06);
	check(!s.layers, "pushing doesn't split the layers");
}
static void fold() { // a material that stretches carries 1.5 x the load at which it starts to give; the anchor holds the sides and adds some
	Case c(SHAPE_BEAM);
	c.bend(20);
	c.part.material.stretch = c.part.material.stretch_z = 0.6f;
	const Stretch s = pull_apart(c);
	near("bent until it folds", 20*s.peak_load, 35*250/98.0, 0.12);
	check(!s.snapped, "folds instead of snapping");
}
static void brittle() {
	Case c(SHAPE_BEAM);
	c.bend(20);
	c.part.material.stretch = 35/2580.0f;
	c.part.material.stretch_z = 31/2060.0f;
	const Stretch s = pull_apart(c);
	near("brittle: snaps without giving", 20*s.peak_load, 35*(1000/6.0)/98, 0.15);
	check(s.snapped&&s.give_load==0, "no warning before it snaps");
}
static std::shared_ptr<GCode> printed_beam(float spacing, Vec3 middle) { // 100 x 10 x 10 mm out of lines along x, 0.5 mm wide and 0.2 mm high
	auto g = std::make_shared<GCode>();
	g->layer = 0.2f;
	const float real = 0.5f-0.2146f*0.2f; // where a slicer puts the next line, because of the round sides
	const int across = (int)std::lround(10/real);
	for(int k=0; k<50; k++) for(int j=0; j<across; j++) {
		const bool wall = j<2||j>=across-2||k<4||k>=46;
		if(!wall&&j%(int)spacing) continue;
		const float y=-5+(j+0.5f)*10/across, z=-4.9f+0.2f*k;
		g->beads.push_back({middle+Vec3{-50, y, z}, middle+Vec3{50, y, z}, 0.5f, 0.2f, wall ? Bead::OUTER_WALL : Bead::SPARSE});
	}
	return g;
}
static void lines() { // the real lines of a G-code
	Case c(SHAPE_BEAM);
	c.bend(20);
	printf("  [middle of the file: %.1f %.1f %.1f]\n", c.mesh.source_center.x, c.mesh.source_center.y, c.mesh.source_center.z);
	const Result solid = c.run();
	c.part.printed = printed_beam(1, c.mesh.source_center);
	const Result full = c.run();
	near("printed full: weight", full.grams, solid.grams, 0.02);
	near("printed full: bends like a solid one", full.bend, solid.bend, 0.03);
	c.part.printed = printed_beam(5, c.mesh.source_center);
	const Result sparse = c.run();
	double plastic = 0;
	for(const Bead& b : c.part.printed->beads) plastic += 100*(b.width-0.2146*b.height)*b.height;
	near("printed with infill: weight", sparse.grams, plastic/1000*c.part.material.density, 0.02);
	// walls 2 x 0.476 and 0.8 mm around lines along the beam that fill 1/5 of the rest
	const double t=2*10/21.0, I=10000/12.0, inner=(10-2*t)*std::pow(8.4, 3)/12, least=I-inner, most=I-0.8*inner;
	check(sparse.bend>0.97*solid.bend*I/most&&sparse.bend<1.05*solid.bend*I/least, "printed with infill: bends between only walls and walls with straight lines");
	printf("  [%.3f mm; %.3f to %.3f]\n", sparse.bend, solid.bend*I/most, solid.bend*I/least);
}
static void between() { // a wall that is never a whole number of blocks thick, because a high block on it sets the size of the grid
	for(const float t : {3.0f, 3.2f, 3.4f, 3.6f}) {
		Case c(SHAPE_BEAM);
		const float L=100, W=10, high=23;
		TriMesh m;
		auto box = [&](Vec3 a, Vec3 b) {
			const Vec3 q[8] = {{a.x, a.y, a.z}, {b.x, a.y, a.z}, {b.x, b.y, a.z}, {a.x, b.y, a.z}, {a.x, a.y, b.z}, {b.x, a.y, b.z}, {b.x, b.y, b.z}, {a.x, b.y, b.z}};
			static const int f[12][3] = {{0,2,1},{0,3,2},{4,5,6},{4,6,7},{0,1,5},{0,5,4},{1,2,6},{1,6,5},{2,3,7},{2,7,6},{3,0,4},{3,4,7}};
			for(const auto& i : f) for(int k : i) m.v.push_back(q[k]);
		};
		box({0, 0, 0}, {L, W, t});
		box({L, 0, 0}, {L+10, W, high});
		m.normalize();
		c.mesh = m;
		c.part.mm = m.source_size;
		c.f = find_features(m, c.part.mm);
		c.part.material = {"test", 2500, 2500, 50, 50, 0.1f, 0.1f, 1, false};
		c.part.detail = 1;
		const float x0=-(L+10)/2, z0=-high/2;
		c.part.anchors = {face({x0, 0, z0+t/2}, {-1, 0, 0})};
		Force f;
		f.place = face({-x0, 0, 0}, {1, 0, 0});
		f.newton = 2;
		f.aim({0, 0, -1});
		c.part.forces = {f};
		const Result r = c.run();
		const double I=W*t*t*t/12;
		Vec3 move;
		float u;
		r.at({x0+L, 0, z0+t/2}, move, u);
		char s[64];
		snprintf(s, sizeof(s), "%.1f mm thick (%.2f blocks): bending", t, t/r.cell.z);
		near(s, -move.z, 2/(2500*I)*((L+10)*L*L/2-L*L*L/6), 0.03);
		u = 0; // the highest value there, like "first damage" does it
		for(int k=0; k<=r.n[2]; k++) { const size_t q = r.index((int)std::lround(L/2/r.cell.x), r.n[1]/2, k); if(r.used[q]) u = std::max(u, r.usage[q]); }
		near("stress on top", u, 2*(L+10-L/2)*(t/2)/I/50, 0.06);
	}
}
static void outside() { // which printed lines can be seen: a 40 x 40 x 5 mm plate with a 10 mm square hole and a 20 mm block on it
	GCode g;
	auto loop = [&](float x, float y, float half, float z) {
		const Vec3 q[4] = {{x-half, y-half, z}, {x+half, y-half, z}, {x+half, y+half, z}, {x-half, y+half, z}};
		for(int i=0; i<4; i++) g.beads.push_back({q[i], q[(i+1)%4], 0.4f, 0.2f, Bead::OUTER_WALL});
	};
	std::vector<int> want; // for the inner lines
	for(int l=0; l<50; l++) {
		const float z = 0.2f*l+0.1f;
		if(l<25) { loop(0, 0, 20, z); loop(-12, 0, 5, z); } else loop(10, 0, 8, z);
		if(l<25) { g.beads.push_back({{-15, 15, z}, {-5, 15, z}, 0.4f, 0.2f, Bead::SOLID}); want.push_back(l==0||l==24); } // beside the block
		g.beads.push_back({{5, 0, z}, {15, 0, z}, 0.4f, 0.2f, Bead::SPARSE}); // inside of the block
		want.push_back(l==0||l==49);
	}
	const auto seen = lines_outside(g);
	size_t k=0, wrong=0;
	for(size_t i=0; i<g.beads.size(); i++) wrong += g.beads[i].kind==Bead::OUTER_WALL ? !seen[i] : seen[i]!=want[k++];
	check(wrong==0&&k==want.size(), "draws the lines that can be seen from outside");
}
static void tilted() { // layers at an angle, and models that stand at an angle
	Case c(SHAPE_BEAM);
	c.bend(500);
	c.part.forces[0].turn = c.part.forces[0].tilt = 0; // pulled along x
	const float a = 40*3.14159265f/180;
	c.part.layers = {std::cos(a), 0, std::sin(a)};
	const Result r = c.run();
	const Material& m = c.part.material;
	const double C=std::cos(a), S=std::sin(a), v=0.35, shear=m.stiffness_z/(2*(1+v)), stress=500/100.0;
	const double soft = std::pow(C, 4)/m.stiffness_z+std::pow(S, 4)/m.stiffness+C*C*S*S*(1/shear-2*v/m.stiffness);
	Vec3 near_end, near_start;
	float u;
	r.at({30, 0, 0}, near_end, u);
	r.at({-30, 0, 0}, near_start, u);
	near("tilted layers: stretch", (near_end.x-near_start.x)/60, stress*soft, 0.01);
	r.at({0, 0, 0}, near_end, u);
	near("tilted layers: load between them", u, stress*std::sqrt(std::pow(C*C/m.strength_z, 2)+std::pow(C*S/(0.6*m.strength_z), 2)), 0.01);

	Case b(SHAPE_BRACKET);
	auto file = std::make_shared<Model>();
	file->mesh = b.mesh;
	file->features = b.f;
	const Vec3 h = b.part.mm*b.mesh.half;
	for(const auto& hole : b.f.holes) { Patch p; p.kind = Patch::HOLE; p.point = b.part.mm*hole.center; p.normal = hole.axis; b.part.anchors.push_back(p); }
	Force f;
	f.place = spot({h.x-8, 0, -h.z+6}, {0, 0, 1}, 3);
	f.newton = 20;
	b.part.forces = {f};
	b.part.detail = 0;
	const Result before = b.run();
	const auto model = turned(file, {25, -40, 70});
	Part p = b.part; // the same part, turned together with its anchors and forces
	p.mm = b.part.mm/file->mesh.source_size*model->mesh.source_size;
	const Frame g = model->frame(p.mm);
	auto move = [&](Patch& q) { q.point = g(q.point); q.normal = g.direction(q.normal); };
	for(Patch& q : p.anchors) move(q);
	move(p.forces[0].place);
	p.forces[0].aim(g.direction(f.direction()));
	check(find_features(model->mesh, p.mm).holes.size()==model->features.holes.size(), "turned: still two holes");
	const Features again = find_features(model->mesh, p.mm);
	float off = 0;
	for(const auto& x : again.holes) { float best = 1; for(const auto& y : model->features.holes) best = std::min(best, length(x.center-y.center)); off = std::max(off, best); }
	check(off<1e-3f, "turned: the holes moved along");
	Analysis other;
	const Result after = other.run(file->mesh, file->features, in_file(p, *model));
	near("turned: same bending", after.bend, before.bend, 0.001);
	near("turned: same load", after.weak[0].usage, before.weak[0].usage, 0.001);
	check(length(after.weak[0].p-g(before.weak[0].p))<0.5f, "turned: weak spot moved along");
	Vec3 m1, m2;
	float u1, u2;
	before.at(f.place.point, m1, u1);
	after.at(p.forces[0].place.point, m2, u2);
	check(length(m2-g.direction(m1))<0.01f*length(m1), "turned: moves the same way");
	const Vec3 t = {-35, 80, -120}, back = angles_of(rotation(t.x, t.y, t.z));
	check(length(back-t)<0.01f, "angles there and back");
	const Vec3 down = rotation_between({0.3f, -0.5f, 0.8f}, {0, 0, -1})*Vec3{0.3f, -0.5f, 0.8f};
	check(down.z<-0.98f&&std::fabs(down.x)+std::fabs(down.y)<1e-4f, "lays a side down");
}
static void cancel() { // stopping at any moment must not spoil the next calculation, and the progress never goes back
	Case c(SHAPE_BRACKET);
	c.part.detail = 0;
	c.part.folding = true; // the last stage
	const Vec3 h = c.part.mm*c.mesh.half;
	c.part.anchors = {face({-h.x, 0, 10}, {-1, 0, 0})};
	Force f;
	f.place = spot({h.x-8, 0, -h.z+6}, {0, 0, 1}, 5);
	f.newton = 20;
	c.part.forces = {f};
	bool rising = true;
	int stages=0, calls=0;
	Stage stage = DIVIDING;
	float share = 0;
	const Result right = Analysis().run(c.mesh, c.f, c.part, [&](Stage s, float q) {
		rising = rising&&s>=stage&&(s!=stage||q>=share)&&q>=0&&q<=1;
		if(s!=stage||!calls) stages++;
		stage = s;
		share = q;
		calls++;
		return true;
	});
	check(right.ok&&rising&&stages==5, "progress goes through all five stages and never back");
	c.part.layers = {0, 1, 0};
	const Result other = Analysis().run(c.mesh, c.f, c.part);
	const Result* wanted = &right;
	bool good=true, quick=true, stopped=true;
	auto stop_at = [&](Stage s, float q) { // then calculate the same, all in one Analysis
		Clock::time_point asked;
		const Result a = c.analysis.run(c.mesh, c.f, c.part, [&](Stage t, float r) { const bool go = t<s||(t==s&&r<q); if(!go) asked = Clock::now(); return go; });
		stopped = stopped&&a.cancelled&&!a.ok;
		quick = quick&&std::chrono::duration<double>(Clock::now()-asked).count()<0.3;
		const Result b = c.analysis.run(c.mesh, c.f, c.part);
		good = good&&b.ok&&std::fabs(b.bend/wanted->bend-1)<1e-5f&&std::fabs(b.weak[0].usage/wanted->weak[0].usage-1)<1e-5f&&b.unknowns==wanted->unknowns;
	};
	for(const auto& s : {std::pair<Stage, float>{DIVIDING, 0.5f}, {PREPARING, 0}, {PREPARING, 0.6f}, {SOLVING, 0}, {SOLVING, 0.5f}, {FINDING, 0}, {FOLDING, 0}, {FOLDING, 0.3f}}) { // an even number: ends with "right"
		wanted = wanted==&right ? &other : &right; // in turns, so that all stages are needed every time
		c.part.layers = wanted==&right ? Vec3{0, 0, 1} : Vec3{0, 1, 0};
		stop_at(s.first, s.second);
	}
	check(std::fabs(other.bend/right.bend-1)>1e-3f, "[the two really differ]");
	check(stopped, "stops when told to, at every stage");
	check(quick, "stops within 0.3 s");
	check(good, "the next calculation is the same as without stopping");
	stopped = good = true;
	stop_at(SOLVING, 0.5f); // now only the solving is stopped, with the grid from before
	check(stopped&&good, "also when only the forces changed");

	c.part.gpu = false; // the same on the processor
	const Result slow = c.analysis.run(c.mesh, c.f, c.part, [&](Stage t, float r) { return t<SOLVING||r<0.5f; }), again = c.analysis.run(c.mesh, c.f, c.part);
	check(slow.cancelled&&again.ok&&std::fabs(again.bend/right.bend-1)<1e-4f, "and on the processor");
	c.part.gpu = true;

	size_t steps = 0;
	float most = 0;
	rising = true;
	int extra = 0;
	const Stretch s = c.analysis.stretch(c.mesh, c.f, c.part, [&](const Stretch& q) { steps = q.steps.size(); rising = rising&&q.most>=most; most = q.most; return true; }, [&](Stage, float) { return steps<4||++extra<3; }); // stops inside of solving
	check(!s.done&&s.error.empty()&&s.steps.size()==4&&rising&&most>0, "the break test stops in the middle of a step");
	const Result after = c.analysis.run(c.mesh, c.f, c.part);
	check(after.ok&&std::fabs(after.bend/right.bend-1)<1e-5f, "and the next calculation is right");
}
static void mount() { // springy anchors
	const Material iso = {"", 2500, 2500, 35, 35, 0.1f, 0.1f, 1.2f, false};
	const int own = mount_count-1;
	for(int how=0; how<4; how++) { // 100 x 10 x 10 mm on springs, against theory: pulled, bent, the same on the processor, and bent on something very soft
		Case c(SHAPE_BEAM);
		c.part.material = iso;
		c.bend(20);
		c.part.gpu = how!=2;
		const Result fixed = c.run();
		const float k = how==3 ? 0.05f : 40;
		c.part.anchors[0].mount = own;
		c.part.anchors[0].firm = k;
		if(how==0) {
			c.part.forces[0].turn = c.part.forces[0].tilt = 0;
			const Result r = c.run();
			near("pulled away", r.bend, 20/(k*100)+20*100/(2500.0*100), 0.01);
			near("of that the springs", r.give, 20/(k*100), 0.03);
			continue;
		}
		const Result r = c.run();
		const double I = 10000/12.0;
		near(how==3 ? "more bending, very soft" : "more bending", r.bend-fixed.bend, 20*1e4/(k*I)+20/(k*100), 0.02);
		near("the middle is loaded the same", usage_at(r, {0, 0, 5}), usage_at(fixed, {0, 0, 5}), 0.01);
	}
	{ // pushed lengthwise: folds earlier if its foot can tilt. Theory: b tan(b) = k L/E, force b^2 E I/L^2
		Case c(SHAPE_BEAM);
		c.part.material = iso;
		c.bend(20);
		c.part.detail = 0;
		c.part.folding = true;
		c.part.forces[0].turn = 180;
		c.part.forces[0].tilt = 0;
		c.part.anchors[0].mount = own;
		c.part.anchors[0].firm = 40;
		const Result r = c.run();
		double b = 0.5;
		for(int i=0; i<100; i++) b = std::atan(40*100/2500.0/b);
		near("folds sideways", 20*r.folds_ideal, b*b*2500*(10000/12.0)/1e4, 0.03);
	}
	{ // both screw holes of the bracket on something very stiff: as good as perfectly stiff
		Case c(SHAPE_BRACKET);
		c.part.detail = 0;
		for(const auto& hole : c.f.holes) { Patch a; a.kind = Patch::HOLE; a.point = c.part.mm*hole.center; a.normal = hole.axis; c.part.anchors.push_back(a); }
		const Vec3 h = c.part.mm*c.mesh.half;
		c.part.forces.resize(1);
		c.part.forces[0].place = spot({h.x-8, 0, -h.z+6}, {0, 0, 1}, 5);
		c.part.forces[0].newton = 20;
		const Result fixed = c.run();
		for(Patch& a : c.part.anchors) { a.mount = own; a.firm = 1e6f; }
		const Result r = c.run();
		near("very stiff springs are like none", r.bend, fixed.bend, 0.002);
		near("also for the first damage", r.weak[0].usage, fixed.weak[0].usage, 0.01);
		float before = r.bend;
		for(int m=1; m<own; m++) {
			for(Patch& a : c.part.anchors) a.mount = m;
			const Result q = c.run();
			const MountSpring s = mount_spring(c.part.anchors[0], c.mesh, c.f, c.part.mm, 200);
			printf("    %s: %.3g and %.3g N/mm3, bends %.3f mm, mount %.3f mm, first damage %.1f N\n", mounts[m].name, s.normal, s.sideways, q.bend, q.give, 20*q.damage());
			check(q.ok&&(m==3 ? q.bend<before : q.bend>before), m==3 ? "plastic gives less than wood" : "softer than the one before");
			before = q.bend;
		}
		c.part.anchors[1].mount = 0;
		const Result mixed = c.run();
		check(mixed.ok&&mixed.bend>fixed.bend&&mixed.bend<before, "one hole on tape, the other one stiff");
	}
	{ // the peak at the edge of a stiff anchor is gone on wood
		float first[2][3];
		for(int m : {0, 2}) for(int d=0; d<3; d++) {
			Case c(SHAPE_BEAM);
			c.bend(20);
			c.part.detail = d;
			c.part.anchors = {spot({0, 0, 5}, {0, 0, 1}, 4.5f)};
			c.part.anchors[0].mount = m;
			const Result r = c.run();
			first[m/2][d] = 20*r.damage();
			printf("    %s, %s: %.1f N%s\n", mounts[m].name, details[d].name, first[m/2][d], r.peak==PEAK_ANCHOR ? ", at the edge" : "");
			check(r.ok&&(r.peak==PEAK_ANCHOR)==(m==0), m ? "no peak at the edge" : "a peak at the edge");
		}
		check(std::fabs(first[1][0]/first[1][2]-1)<0.15f, "the first damage hardly depends on the detail");
		// glued spot with radius a: the bending moment F l pulls at its edge with 4 F l/(pi a^3), and that splits the layers
		near("breaks at the glue", first[1][2], M_PI*std::pow(4.5, 3)/(4*50)*materials[0].strength_z, 0.25);
	}
	Setup s;
	s.part.anchors.push_back(spot({1, 2, 3}, {0, 0, 1}, 4));
	s.part.anchors[0].mount = own;
	s.part.anchors[0].firm = 12.5f;
	const Setup t = read_setup(write_setup(s));
	check(t.part.anchors.size()==1&&t.part.anchors[0].mount==own&&t.part.anchors[0].firm==12.5f, "saved with the setup");
	check(read_setup("strength-test setup 1\nanchor\nplace 0\n").part.anchors[0].mount==0, "older setups stay perfectly stiff");
}
static void mount_break() { // the break test: a softer mount moves the part, but hardly changes at which force it breaks
	float peak[3];
	for(int m : {0, 1, 2}) {
		Case c(SHAPE_BEAM);
		c.bend(20);
		c.part.anchors[0].mount = m==1 ? 2 : m==2 ? mount_count-1 : 0;
		c.part.anchors[0].firm = 100;
		const Clock::time_point t = Clock::now();
		const Stretch s = c.analysis.stretch(c.mesh, c.f, c.part, [](const Stretch&) { return true; });
		peak[m] = 20*s.peak_load;
		printf("    %s: %.1f N at %.1f mm, %zu steps, %.0f s %s\n", mounts[c.part.anchors[0].mount].name, peak[m], s.peak_move, s.steps.size(), std::chrono::duration<double>(Clock::now()-t).count(), s.error.c_str());
	}
	check(std::fabs(peak[1]/peak[0]-1)<0.15f&&std::fabs(peak[2]/peak[0]-1)<0.15f, "breaks at about the same force");
}
static void settings() {
	const string path = (std::filesystem::temp_directory_path()/("strength-test-"+std::to_string(getpid())+".txt")).string();
	check(load_settings(path).automatic, "calculates on every change unless told otherwise");
	Settings s;
	s.automatic = false;
	save_settings(path, s);
	check(!load_settings(path).automatic, "remembers the setting");
	std::filesystem::remove(path);
	check(write_setup(Setup()).find("calculate")==string::npos, "a setup doesn't hold it");
}
static void changes() { // every setting has to reach the result, also when the calculation remembers the last one
	Case c(SHAPE_BEAM);
	c.bend(20);
	c.part.detail = 0;
	const Result a = c.analysis.run(c.mesh, c.f, c.part);
	c.part.layers = {1, 0, 0};
	const Result b = c.analysis.run(c.mesh, c.f, c.part);
	check(b.ok&&std::fabs(b.bend/a.bend-1)>0.05f, "layer direction");
	c.part.detail = 1;
	const Result d = c.analysis.run(c.mesh, c.f, c.part);
	check(d.ok&&d.unknowns>2*b.unknowns, "detail");
	size_t coarse = 0;
	c.analysis.stretch(c.mesh, c.f, c.part, [&](const Stretch& s) { if(s.steps.size()>1&&s.steps[1].state) coarse = s.steps[1].state->unknowns; return !coarse; });
	check(coarse&&2*coarse<d.unknowns, "the stretch test uses its own grid");
	c.part.anchors[0].kind = Patch::SPOT;
	c.part.anchors[0].radius = 2;
	const Result e = c.analysis.run(c.mesh, c.f, c.part);
	check(e.ok&&e.bend>1.05f*d.bend, "kind of anchor");
	c.part.infill = 0.3f;
	const Result g = c.analysis.run(c.mesh, c.f, c.part);
	check(g.ok&&g.bend>1.1f*e.bend, "infill");
}
static void solver() { // the solver without a matrix against the one with it
	double K[24][24]={}, piece[8][24][24]={}; // a springy cube, good enough for this, and what each eighth of it adds
	for(int q=0; q<8; q++) {
		double B[6][24] = {};
		const double g = 0.5/std::sqrt(3.0);
		for(int a=0; a<8; a++) {
			double w[3], d[3];
			for(int i=0; i<3; i++) { const double x = 0.5+(q>>i&1 ? g : -g); w[i] = a>>i&1 ? x : 1-x; d[i] = a>>i&1 ? 1 : -1; }
			const double x=d[0]*w[1]*w[2], y=w[0]*d[1]*w[2], z=w[0]*w[1]*d[2];
			const int j = 3*a;
			B[0][j]=x; B[1][j+1]=y; B[2][j+2]=z; B[3][j]=y; B[3][j+1]=x; B[4][j+1]=z; B[4][j+2]=y; B[5][j]=z; B[5][j+2]=x;
		}
		for(int i=0; i<24; i++) for(int j=0; j<24; j++) {
			double& t = piece[q][i][j];
			for(int k=0; k<6; k++) t += (k<3 ? 1.0 : 0.5)*B[k][i]*B[k][j]*250;
			t += (B[0][i]+B[1][i]+B[2][i])*(B[0][j]+B[1][j]+B[2][j])*250;
			K[i][j] += t;
		}
	}
	double soft[24][24];
	for(int i=0; i<24; i++) for(int j=0; j<24; j++) soft[i][j] = 0.4*K[i][j]+(i==j ? 20 : 0); // stands for a cell that the surface goes through
	for(int kind=0; kind<3; kind++) {
		static const char* const names[] = { "hollow with thin walls", "stiff next to soft", "long thin strip" };
		static const int sizes[3][3] = { {40, 25, 25}, {40, 12, 12}, {400, 20, 2} };
		const int* const n = sizes[kind];
		const size_t nx=n[0]+1, ny=n[1]+1, nz=n[2]+1;
		std::vector<uint8_t> solid;
		std::vector<float> fill;
		std::vector<int32_t> cut, number(nx*ny*nz, -2);
		uint32_t random = 1;
		for(int z=0; z<n[2]; z++) for(int y=0; y<n[1]; y++) for(int x=0; x<n[0]; x++) {
			random = random*1664525u+1013904223u;
			solid.push_back(kind||x%8==0||y%8==0||z==0||z==n[2]-1);
			fill.push_back(kind==1&&random>>30==0 ? 1e-3f : 1);
			cut.push_back(kind<2&&(random>>20&7)==0 ? 0 : -1);
			if(solid.back()) for(int a=0; a<8; a++) number[(x+(a&1))+nx*((y+(a>>1&1))+ny*(z+(a>>2)))] = x+(a&1) ? 0 : -1;
		}
		Blocks b;
		for(int a=0; a<3; a++) { b.n[a] = n[a]; b.cell[a] = 0.5; }
		for(int32_t& i : number) if(i==0) i = (int32_t)b.free++;
		b.solid=solid.data(); b.fill=fill.data(); b.cut=cut.data(); b.number=number.data(); b.whole=K[0]; b.cuts={soft[0]};
		auto own = [&](size_t c, double k[24][24]) { // some cells are only partly full, all of them in another way
			if(kind==2||c%5) return false;
			for(int i=0; i<24; i++) for(int j=0; j<24; j++) { k[i][j] = 0; for(int q=0; q<8; q++) k[i][j] += (0.1+(c>>q&1))*piece[q][i][j]; }
			return true;
		};
		b.own = own;
		if(kind<2) for(size_t q=0; q<number.size(); q++) if(q%nx==nx-1&&q/nx%3==0&&number[q]>=0) b.springs.push_back({number[q], {900, 500, 300, 200, -100, 50}}); // some nodes at the end are held by slanted springs
		auto assemble = [&](Matrix& m, const float* fill) {
			std::vector<std::vector<std::pair<ptrdiff_t, double>>> rows(3*b.free);
			for(size_t c=0; c<solid.size(); c++) if(solid[c]) {
				const size_t x=c%n[0], y=c/n[0]%n[1], z=c/n[0]/n[1];
				int32_t at[8];
				for(int a=0; a<8; a++) at[a] = number[(x+(a&1))+nx*((y+(a>>1&1))+ny*(z+(a>>2)))];
				double mine[24][24];
				const auto& k = own(c, mine) ? mine : cut[c]<0 ? K : soft;
				for(int i=0; i<24; i++) for(int j=0; j<24; j++) if(at[i/3]>=0&&at[j/3]>=0) rows[3*(size_t)at[i/3]+i%3].push_back({3*(ptrdiff_t)at[j/3]+j%3, fill[c]*k[i][j]});
			}
			static const int which[3][3] = {{0, 3, 5}, {3, 1, 4}, {5, 4, 2}};
			for(const auto& p : b.springs) for(int i=0; i<3; i++) for(int j=0; j<3; j++) rows[3*(size_t)p.node+i].push_back({3*(ptrdiff_t)p.node+j, p.k[which[i][j]]});
			m.ptr.assign(1, 0);
			for(auto& r : rows) {
				std::sort(r.begin(), r.end(), [](const auto& p, const auto& q) { return p.first<q.first; });
				for(size_t i=0; i<r.size(); i++) { if(i&&r[i].first==r[i-1].first) m.val.back() += r[i].second; else { m.col.push_back(r[i].first); m.val.push_back(r[i].second); } }
				m.ptr.push_back((ptrdiff_t)m.col.size());
			}
			m.coords.resize(3*b.free);
			for(size_t q=0; q<number.size(); q++) if(number[q]>=0) { double* p = &m.coords[3*(size_t)number[q]]; p[0]=0.5*(q%nx); p[1]=0.5*(q/nx%ny); p[2]=0.5*(q/nx/ny); }
		};
		std::vector<double> force(3*b.free, 0.0), wanted, x;
		for(size_t q=0; q<number.size(); q++) if(q%nx==nx-1&&number[q]>=0) force[3*(size_t)number[q]+2] = -1;
		int steps;
		double error;
		Matrix m;
		LinearSolver old, now;
		if(kind<2) {
			assemble(m, fill.data());
			old.set_matrix(m, false);
			old.solve(force, wanted, steps, error, 1e-9);
		}
		auto same = [&](double allowed) {
			double off=0, all=0;
			for(size_t i=0; i<x.size(); i++) { off += (x[i]-wanted[i])*(x[i]-wanted[i]); all += wanted[i]*wanted[i]; }
			return x.size()==wanted.size()&&off<allowed*allowed*all;
		};
		for(const bool gpu : {true, false}) {
			now.set_blocks(b, gpu, assemble);
			x.clear();
			now.solve(force, x, steps, error, 1e-9);
			if(wanted.empty()) wanted = x; // with the matrix this one doesn't settle: card against processor
			char text[200];
			snprintf(text, sizeof(text), "%s: %s (%d steps, %s)", names[kind], kind<2 ? "the same as with the matrix" : "settles", steps, now.device().c_str());
			check(error<=1e-9&&steps<120&&same(1e-5)&&now.device().find("whole matrix")==std::string::npos, text);
		}
		if(kind!=1) continue;
		for(size_t c=0; c<fill.size(); c+=3) fill[c] *= 0.01f; // other values
		assemble(m = Matrix(), fill.data());
		old.set_matrix(m, false);
		old.solve(force, wanted, steps, error, 1e-9);
		now.replace_fill(fill.data(), false);
		now.solve(force, x, steps, error, 1e-9);
		check(same(1e-5), "other stiffness of the cells");
		int calls = 0;
		now.watch = [&](bool, double) { return ++calls<4; };
		x.clear();
		bool stopped = false;
		try { now.solve(force, x, steps, error, 1e-9); } catch(const Cancelled&) { stopped = true; }
		now.watch = nullptr;
		now.solve(force, x, steps, error, 1e-9);
		check(stopped&&same(1e-5), "cancelled, and then finished");
		now.solve(force, x = {}, steps, error, 1e-9, 5);
		check(steps==5&&error>1e-9&&now.device().find("whole matrix")==std::string::npos, "stops after the number of steps that is allowed");
	}
}
static void detail() { // how much does the breaking load depend on the cell size?
	for(Shape s : {SHAPE_BRACKET, SHAPE_HOOK}) {
		printf("  %s\n", shape_names[s]);
		double load[3], bend[3];
		Vec3 where[3];
		int sharp = 0;
		for(int d=0; d<3; d++) {
			Case c(s);
			c.part.detail = d;
			c.bend(50);
			const Vec3 h = c.part.mm*c.mesh.half;
			if(s==SHAPE_BRACKET) {
				c.part.anchors.clear();
				for(const auto& hole : c.f.holes) { Patch a; a.kind = Patch::HOLE; a.point = c.part.mm*hole.center; a.normal = hole.axis; c.part.anchors.push_back(a); }
				c.part.forces[0].place = spot({h.x-8, 0, -h.z+6}, {0, 0, 1}, 5);
			} else {
				c.part.anchors = {face({-h.x, 0, h.z-20}, {-1, 0, 0})};
				c.part.forces[0].place = spot({0, 0, -h.z+5}, {0, 0, 1}, 5);
			}
			const Result r = c.run();
			load[d] = r.ok ? 50/r.weak[0].usage : 0;
			sharp += r.ok&&r.peak==PEAK_CORNER;
			bend[d] = r.bend;
			where[d] = r.ok ? r.weak[0].p : Vec3{1e6f*d, 0, 0};
			if(r.ok) for(const WeakSpot& w : r.weak) printf("    breaks at %.0f N, at %.1f %.1f %.1f, %s\n", 50/w.usage, w.p.x, w.p.y, w.p.z, w.layers ? "layers" : "plastic");
		}
		if(s==SHAPE_HOOK) near("Balanced and Fine agree", load[1], load[2], 0.25);
		else { // it breaks at a sharp inner corner
			near("Fast and Fine agree on the first damage at a sharp corner", load[0], load[2], 0.12);
			near("Balanced and Fine too", load[1], load[2], 0.10);
			check(sharp==3, "all of them know that it is a sharp corner");
			for(Vec3& p : where) p.y = std::fabs(p.y); // left and right are the same
			check(length(where[1]-where[2])<3, "Balanced and Fine agree on the place");
			near("Balanced and Fine agree on the bending", bend[1], bend[2], 0.05);
		}
	}
}

bool gcode_tests();                    // gcode_tests.cpp
bool infill_tests();                   // infill_tests.cpp
bool benchmark_tests(const string& only); // benchmarks.cpp
bool buckling_tests(const string& only);  // buckling_tests.cpp

int run_tests(const string& name) {
	const std::pair<const char*, void(*)()> all[] = { {"features", features}, {"beam", beam}, {"metal", metal}, {"hole", hole}, {"peaks", peaks}, {"infill", infill}, {"changes", changes}, {"cancel", cancel}, {"mount", mount}, {"mount-break", mount_break}, {"settings", settings}, {"tilted", tilted}, {"lines", lines}, {"outside", outside}, {"between", between}, {"curve", curve}, {"pull", pull}, {"split", split}, {"tear", tear}, {"push", push}, {"fold", fold}, {"brittle", brittle}, {"same", same_result}, {"mistakes", mistakes}, {"detail", detail}, {"solver", solver},
		{"gcode", [] { failed |= !gcode_tests(); }}, {"pockets", [] { failed |= !infill_tests(); }}, {"benchmarks", [] { failed |= !benchmark_tests(""); }}, {"buckling", [] { failed |= !buckling_tests(""); }} };
	bool any = false;
	for(const auto& t : all) if(name.empty()||name==t.first) {
		any = true;
		printf("%s\n", t.first);
		try { t.second(); }
		catch(const std::exception& e) { check(false, e.what()); } // for example: other programs use the memory of the graphics card
	}
	if(!any&&name.rfind("benchmarks:", 0)==0) { any = true; failed |= !benchmark_tests(name.substr(11)); } // one of them
	if(!any&&name.rfind("buckling:", 0)==0) { any = true; failed |= !buckling_tests(name.substr(9)); }
	if(!any) { printf("There is no test \"%s\".\n", name.c_str()); return 1; }
	printf(failed ? "\nSome tests FAILED.\n" : "\nAll tests passed.\n");
	return failed;
}
