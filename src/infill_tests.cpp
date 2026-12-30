#include "analysis.hpp"
#include "features.hpp"
#include "gcode.hpp"
#include "infill.hpp"
#include "verdict.hpp"
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <string>

// Real pockets of a G-code: hollow beams of printed lines against beam theory, and a sliced block with too little infill.
static bool failed;
static void check(bool ok, const std::string& what) { printf("  %s  %s\n", ok ? "ok    " : "FAILED", what.c_str()); fflush(stdout); failed |= !ok; }
static void near(const char* what, double value, double expected, double percent) {
	char b[300];
	snprintf(b, sizeof(b), "%s: %.4g, expected %.4g (%+.1f %%, allowed %.0f %%)", what, value, expected, 100*(value/expected-1), percent);
	check(std::fabs(value/expected-1)<=0.01*percent, b);
}
static void box(TriMesh& m, float l, float w, float h, Vec3 x, Vec3 y) { // around the middle, standing on z = 0
	static const int f[12][3] = {{0,2,1},{0,3,2},{4,5,6},{4,6,7},{0,1,5},{0,5,4},{1,2,6},{1,6,5},{2,3,7},{2,7,6},{3,0,4},{3,4,7}};
	for(const auto& t : f) for(const int k : t) {
		const float a = (k%4==1||k%4==2 ? 0.5f : -0.5f)*l, b = (k%4>=2 ? 0.5f : -0.5f)*w;
		m.v.push_back(a*x+b*y+Vec3{0, 0, k>=4 ? h : 0});
	}
}
static void hollow_beam(float degrees, int detail) { // 100 x 20 x 10 mm: two lines per wall, three ribs inside, four full layers at the bottom and the top
	const float turn=degrees*(float)M_PI/180, wide=0.4f, layer=0.2f, L=100, H=10, W=20;
	const Vec3 x={std::cos(turn), std::sin(turn), 0}, y={-x.y, x.x, 0};
	const int layers=50, across=50;
	auto g = std::make_shared<GCode>();
	g->layer = layer;
	g->line = wide+0.2146f*layer; // round sides: such a line has as much plastic as a box of 0.4 x 0.2 mm
	g->layers = layers;
	double A=0, I=0, web=0;
	for(int i=0; i<layers; i++) for(int j=0; j<across; j++) {
		const bool full=i<4||i>=layers-4, wall=j<2||j>=across-2, rib=j==12||j==25||j==37;
		if(!full&&!wall&&!rib) continue;
		const float z=(i+0.5f)*layer;
		const Vec3 c = ((j+0.5f)*wide-W/2)*y+Vec3{0, 0, z};
		g->beads.push_back({c-(L/2)*x, c+(L/2)*x, g->line, layer, wall ? Bead::OUTER_WALL : full ? Bead::SOLID : Bead::SPARSE});
		A += wide*layer;
		I += wide*layer*((z-H/2)*(z-H/2)+layer*layer/12);
		if(i==layers/2) web += wide*H;
	}
	TriMesh m;
	box(m, L, W, H, x, y);
	m.normalize();
	Part p;
	p.mm = m.source_size;
	p.folding = false;
	const Features f = find_features(m, p.mm);
	const double E=2500, G=E/2.7, N=10;
	p.material.stiffness = p.material.stiffness_z = (float)E;
	p.material.printed = true;
	p.printed = g;
	p.detail = detail;
	Patch held;
	held.kind = Patch::FACE;
	held.point = (-L/2)*x;
	held.normal = -1.0f*x;
	p.anchors = {held};
	Force force;
	force.place = held;
	force.place.point = (L/2)*x;
	force.place.normal = x;
	force.newton = (float)N;
	for(int bent=0; bent<2; bent++) {
		force.aim(bent ? Vec3{0, 0, -1} : x);
		p.forces = {force};
		Analysis a;
		const Result r = a.run(m, f, p);
		if(!r.ok) { check(false, r.error); return; }
		double moved = 0;
		int n = 0;
		for(int i=-4; i<=4; i++) for(int k=-1; k<=1; k+=2) {
			Vec3 q;
			float u;
			if(r.at((L/2)*x+(2.2f*i)*y+Vec3{0, 0, 4.8f*k}, q, u)) { moved += bent ? -q.z : dot(q, x); n++; }
		}
		moved /= std::max(n, 1);
		const std::string name = std::string(bent ? "bent" : "pulled")+" hollow beam, lines turned by "+std::to_string((int)degrees)+" degrees, mm";
		near(name.c_str(), moved, bent ? N*L*L*L/(3*E*I)+N*L/(G*web) : N*L/(E*A), 5);
		if(!bent) near("  its volume, cm3", r.grams/p.material.density, A*L/1000, 1);
		check(r.pockets, "  calculated with real pockets");
	}
}
static void thin_box() { // 20 x 20 x 100 mm, walls of a single line, closed at both ends, pushed together: the walls buckle
	const float wide=0.4f, layer=0.2f, W=20, H=100, middle=W/2-wide/2;
	auto g = std::make_shared<GCode>();
	g->layer = layer;
	g->line = wide+0.2146f*layer;
	g->layers = 500;
	const int across = (int)std::lround(W/wide);
	for(int i=0; i<500; i++) {
		const float z = (i+0.5f)*layer;
		if(i<5||i>=495) { for(int j=0; j<across; j++) { const float y = (j+0.5f)*wide-W/2; g->beads.push_back({{-W/2, y, z}, {W/2, y, z}, g->line, layer, Bead::SOLID}); } continue; }
		for(int side=-1; side<=1; side+=2) {
			g->beads.push_back({{-W/2, side*middle, z}, {W/2, side*middle, z}, g->line, layer, Bead::OUTER_WALL});
			g->beads.push_back({{side*middle, -W/2+wide, z}, {side*middle, W/2-wide, z}, g->line, layer, Bead::OUTER_WALL});
		}
	}
	TriMesh m;
	box(m, W, W, H, {1, 0, 0}, {0, 1, 0});
	m.normalize();
	Part p;
	p.mm = m.source_size;
	p.material.stiffness = p.material.stiffness_z = 2500;
	p.material.strength = p.material.strength_z = 50;
	p.material.printed = true;
	p.printed = g;
	Patch held;
	held.kind = Patch::FACE;
	held.point = {0, 0, -H/2};
	held.normal = {0, 0, -1};
	p.anchors = {held};
	Force force;
	force.place = held;
	force.place.point = {0, 0, H/2};
	force.place.normal = {0, 0, 1};
	force.newton = 100;
	force.aim({0, 0, -1});
	p.forces = {force};
	Analysis a;
	const Result r = a.run(m, find_features(m, p.mm), p);
	if(!r.ok) { check(false, r.error); return; }
	const double b=W-wide, t=wide, stress=4*M_PI*M_PI*2500/(12*(1-0.35*0.35))*(t/b)*(t/b); // long plates that hold each other at the corners
	printf("  [%zu unknowns, %.2f blocks per line, %.0f s, %d tries]\n", r.unknowns, r.cells_per_line, r.seconds, r.fold_steps);
	near("hollow box, load at which its walls buckle, N", 100*r.folds_ideal, stress*4*b*t, 10);
}
static void averaged() { // a bar of nothing but infill, pulled: the stiffness has to be that of its pattern
	for(const Pattern pattern : {PATTERN_GRID, PATTERN_CUBIC}) for(const bool across : {false, true}) {
		TriMesh m;
		box(m, 60, 12, 12, {1, 0, 0}, {0, 1, 0});
		m.normalize();
		Part p;
		p.mm = m.source_size;
	p.folding = false;
		p.detail = 0;
		p.infill = 0.2f;
		p.wall = 0;
		p.pattern = pattern;
		p.material.stiffness = p.material.stiffness_z = 2500;
		p.material.printed = true;
		p.layers = across ? Vec3{1, 0, 0} : Vec3{0, 0, 1};
		const Features f = find_features(m, p.mm);
		Patch held;
		held.kind = Patch::FACE;
		held.point = {-30, 0, 0};
		held.normal = {-1, 0, 0};
		p.anchors = {held};
		Force force;
		force.place = held;
		force.place.point = {30, 0, 0};
		force.place.normal = {1, 0, 0};
		force.newton = 10;
		force.aim({1, 0, 0});
		p.forces = {force};
		Analysis a;
		const Result r = a.run(m, f, p);
		Vec3 q, o;
		float u;
		if(!r.ok||!r.at({15, 0, 0}, q, u)||!r.at({-15, 0, 0}, o, u)) { check(false, r.error); return; }
		const InfillRule i = infill_rule(pattern, 0.2);
		// lines at 45 degrees: 1/E' = (1/E - nu/E)/2 + 1/(4 G)
		const double E = across ? i.Ez : 1/(0.5*(1-i.nu)/i.E+0.25/i.G);
		const std::string name = std::string(pattern_names[pattern])+", 20 %, pulled "+(across ? "across the layers" : "along the layers, lines at 45 degrees")+": stiffness, MPa";
		near(name.c_str(), 10/144.0/((q.x-o.x)/30), 2500*E, 5);
	}
}
static void verdict() { // the infill may only be cleared if the blocks are fine enough to know
	auto answer = [](float per_line, float walls, float infill) {
		Result r;
		r.ok = r.pockets = true;
		r.cells_per_line = per_line;
		r.cells_per_pocket = 5;
		r.places[PLACE_WALL].usage = walls;
		r.places[PLACE_INFILL].usage = infill;
		return infill_answer(r, nullptr, nullptr, nullptr, 1, [](double n) { return std::to_string(n); }).kind;
	};
	check(answer(0.8f, 1, 0.5f)==InfillAnswer::UNKNOWN&&answer(1.2f, 1, 0.5f)==InfillAnswer::UNKNOWN, "coarse blocks, infill not far behind the walls: can't tell");
	check(answer(0.8f, 1, 0.2f)==InfillAnswer::WALLS_FIRST&&answer(2.5f, 1, 0.5f)==InfillAnswer::WALLS_FIRST, "infill far behind, or fine blocks: the walls fail first");
	check(answer(2, 1, 0.75f)==InfillAnswer::UNKNOWN&&answer(3, 1, 0.75f)==InfillAnswer::WALLS_FIRST, "two blocks per line still need some to spare");
	check(answer(0.8f, 0.5f, 1)==InfillAnswer::INFILL_FIRST, "infill far ahead in spite of coarse blocks: it is too weak");
	check(answer(0.75f, 0.9f, 1)==InfillAnswer::UNKNOWN&&answer(2.5f, 0.9f, 1)==InfillAnswer::UNKNOWN&&answer(2.5f, 0.8f, 1)==InfillAnswer::INFILL_FIRST, "infill just ahead: can't tell, with fine blocks a smaller lead is enough");
}
static void sliced_block() { // 50 x 30 x 10 mm, 2 walls, 3 layers at the bottom and the top, 8 % infill. Pressed on 8 mm in the middle
	std::error_code none;
	std::string path = "testdata/block-8-percent.gcode";
	if(!std::filesystem::exists(path)) path = (std::filesystem::read_symlink("/proc/self/exe", none).parent_path()/path).string();
	const auto g = std::make_shared<const GCode>(load_gcode(path));
	const TriMesh m = gcode_mesh(*g);
	Part p;
	p.mm = m.source_size;
	p.folding = false;
	p.infill = 1;
	p.detail = 0;
	const Features f = find_features(m, p.mm);
	const Vec3 h = p.mm*m.half;
	Patch bottom;
	bottom.kind = Patch::FACE;
	bottom.point = {0, 0, -h.z};
	bottom.normal = {0, 0, -1};
	p.anchors = {bottom};
	Force force;
	force.place.point = {0, 0, h.z};
	force.place.normal = {0, 0, 1};
	force.place.radius = 4;
	force.newton = 100;
	force.aim({0, 0, -1});
	p.forces = {force};
	Analysis a, b;
	const Result full = b.run(m, f, p);
	p.printed = g;
	const Result real = a.run(m, f, p);
	if(!real.ok||!full.ok) { check(false, real.error+full.error); return; }
	near("8 % block, plastic, cm3 (the slicer says 4.10)", real.grams/p.material.density, 4.10, 2);
	size_t cells = 0;
	for(const uint8_t s : real.solid) cells += s;
	check(cells<0.6*real.solid.size(), "most of it is empty: "+std::to_string(100*cells/real.solid.size())+" % of the blocks have plastic");
	check(real.lost<0.01f, "no plastic is lost");
	check(real.weak[0].usage>5*full.weak[0].usage, "a full block holds much more");
	const InfillAnswer answer = infill_answer(real, nullptr, &full, nullptr, force.newton, [](double n) { return std::to_string((int)std::lround(n))+" N"; });
	check(answer.kind==InfillAnswer::INFILL_FIRST, "pressed in the middle, the infill fails first: "+answer.text);
}
bool infill_tests() {
	failed = false;
	printf("Printed lines with real pockets\n");
	try {
		hollow_beam(0, 0);
		hollow_beam(30, 1); // slanted lines need finer blocks
		averaged();
		thin_box();
		verdict();
		sliced_block();
	} catch(const std::exception& e) { check(false, e.what()); }
	return !failed;
}
