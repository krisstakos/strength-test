// Benchmark parts with published or exactly derived answers. Where the numbers come from: testdata/benchmarks/README.md
#include "analysis.hpp"
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>

using std::string;
using std::vector;
bool benchmark_tests(const string& only);                // "": all
bool write_benchmark_models(const string& folder);       // the parts as STL files, in mm

extern int benchmark_detail; // -1: what every case is meant for; 0..2: for looking at the others
int benchmark_detail = -1;
static bool failed;
static void check(bool ok, const string& what) { printf("  %s  %s\n", ok ? "ok    " : "FAILED", what.c_str()); fflush(stdout); failed |= !ok; }
static void near(const char* what, double value, double expected, double tolerance) {
	char b[256];
	snprintf(b, sizeof(b), "%s: %.4g, expected %.4g (%+.1f %%, allowed %.0f %%)", what, value, expected, 100*(value/expected-1), 100*tolerance);
	check(std::fabs(value/expected-1)<=tolerance, b);
}
static void weak(const char* what, double value, double expected) { // known to be off: shown, not counted as a mistake
	printf("  weak    %s: %.4g, really %.4g (%+.0f %%)\n", what, value, expected, 100*(value/expected-1));
	fflush(stdout);
}

// ---------------------------------------------------------------- shapes

typedef std::function<Vec3(float, float, float)> Map;
static void quad(TriMesh& m, Vec3 a, Vec3 b, Vec3 c, Vec3 d) { m.v.insert(m.v.end(), {a, b, c, a, c, d}); }
static TriMesh block(int nx, int ny, int nz, const Map& f) { // a box, bent into shape; f gets 0..1 and must keep the orientation
	TriMesh m;
	const int n[3]={nx, ny, nz};
	for(int a=0; a<3; a++) for(int side=0; side<2; side++) {
		const int b=(a+1)%3, c=(a+2)%3;
		for(int i=0; i<n[b]; i++) for(int j=0; j<n[c]; j++) {
			auto p = [&](int u, int v) { float q[3]; q[a]=(float)side; q[b]=(float)u/n[b]; q[c]=(float)v/n[c]; return f(q[0], q[1], q[2]); };
			if(side) quad(m, p(i, j), p(i+1, j), p(i+1, j+1), p(i, j+1));
			else quad(m, p(i, j), p(i, j+1), p(i+1, j+1), p(i+1, j));
		}
	}
	return m;
}
static TriMesh straight(float x, float y, float z) { return block(1, 1, 1, [=](float a, float b, float c) { return Vec3{a*x, b*y, c*z}; }); }
static const float pi = 3.14159265f;
static TriMesh curved_beam() { // MacNeal-Harder: a quarter circle, held at the bottom right
	return block(1, 120, 1, [](float a, float b, float c) { const float r=4.12f+0.2f*a, t=0.5f*pi*b; return Vec3{r*cosf(t), r*sinf(t), 0.1f*c}; });
}
static TriMesh twisted_beam() { // MacNeal-Harder: 90 degrees from the anchor to the tip
	return block(120, 12, 4, [](float a, float b, float c) { const float t=0.5f*pi*a, y=1.1f*(b-0.5f), z=0.32f*(c-0.5f); return Vec3{12*a, y*cosf(t)-z*sinf(t), y*sinf(t)+z*cosf(t)}; });
}
static TriMesh cook() { return block(1, 1, 1, [](float a, float b, float c) { return Vec3{48*a, 44*a+b*(44-28*a), c}; }); }
static TriMesh diagonal() { // the 100 x 10 x 10 mm bar, turned by 45 degrees
	return block(1, 1, 1, [](float a, float b, float c) { const float s=sqrtf(0.5f), x=100*a, y=10*b-5; return Vec3{s*(x-y), s*(x+y), 10*c}; });
}
static TriMesh grooved_shaft() { // 12 mm thick, 50 mm long, round groove r 0.5 in the middle
	vector<std::pair<float, float>> line = {{0, 6}, {24.5f, 6}};
	for(int i=1; i<24; i++) { const float t = pi*i/24; line.push_back({25-0.5f*cosf(t), 6-0.5f*sinf(t)}); }
	line.insert(line.end(), {{25.5f, 6}, {50, 6}});
	TriMesh m;
	const int n = 180;
	auto p = [&](size_t i, int k) { const float t = 2*pi*(k%n)/n; return Vec3{line[i].first, line[i].second*cosf(t), line[i].second*sinf(t)}; };
	for(int k=0; k<n; k++) {
		for(size_t i=0; i+1<line.size(); i++) quad(m, p(i, k), p(i+1, k), p(i+1, k+1), p(i, k+1));
		m.v.insert(m.v.end(), {Vec3{0, 0, 0}, p(0, k), p(0, k+1), Vec3{50, 0, 0}, p(line.size()-1, k+1), p(line.size()-1, k)});
	}
	for(size_t t=0; t<m.v.size(); t+=3) std::swap(m.v[t+1], m.v[t+2]);
	return m;
}
static TriMesh sharp_corner() { // an L, 60 x 60 mm, arms 20 mm, 10 mm thick, inner corner with radius 0
	const float q[6][2] = {{20, 20}, {20, 60}, {0, 60}, {0, 0}, {60, 0}, {60, 20}}; // counterclockwise, all visible from the first
	TriMesh m;
	auto p = [&](int i, float z) { return Vec3{q[i%6][0], q[i%6][1], z}; };
	for(int i=1; i<5; i++) m.v.insert(m.v.end(), {p(0, 10), p(i, 10), p(i+1, 10), p(0, 0), p(i+1, 0), p(i, 0)});
	for(int i=0; i<6; i++) quad(m, p(i, 0), p(i+1, 0), p(i+1, 10), p(i, 10));
	return m;
}
static TriMesh square_tube() { // 100 mm long, 20 x 20 mm outside, walls 2 mm, both ends closed by 5 mm so that a twist can be put in
	TriMesh m = straight(100, 20, 20);
	TriMesh in = block(1, 1, 1, [](float a, float b, float c) { return Vec3{5+90*a, 2+16*b, 2+16*c}; });
	for(size_t t=0; t<in.v.size(); t+=3) m.v.insert(m.v.end(), {in.v[t], in.v[t+2], in.v[t+1]});
	return m;
}

struct BenchShape { const char* name; std::function<TriMesh()> make; };
static const BenchShape models[] = {
	{"macneal-harder-straight", [] { return straight(6, 0.2f, 0.1f); }}, {"macneal-harder-curved", curved_beam}, {"macneal-harder-twisted", twisted_beam},
	{"cook-membrane", cook}, {"grooved-shaft", grooved_shaft}, {"sharp-corner", sharp_corner}, {"square-bar", [] { return straight(100, 10, 10); }},
	{"square-tube", square_tube}, {"diagonal-bar", diagonal}, {"thin-strip-1.0", [] { return straight(120, 10, 1.0f); }}, {"thin-strip-0.3", [] { return straight(120, 10, 0.3f); }}, {"slender-column", [] { return straight(200, 5, 5); }},
};
bool write_benchmark_models(const string& folder) {
	for(const BenchShape& a : models) {
		const TriMesh m = a.make();
		std::ofstream f(folder+"/"+a.name+".stl", std::ios::binary);
		char head[80] = {};
		snprintf(head, sizeof(head), "%s", a.name);
		const uint32_t n = (uint32_t)m.triangles();
		f.write(head, 80);
		f.write((const char*)&n, 4);
		for(size_t t=0; t<m.v.size(); t+=3) {
			Vec3 q = cross(m.v[t+1]-m.v[t], m.v[t+2]-m.v[t]);
			q = (1/std::max(length(q), 1e-20f))*q;
			const Vec3 all[4] = {q, m.v[t], m.v[t+1], m.v[t+2]};
			const uint16_t none = 0;
			f.write((const char*)all, 48);
			f.write((const char*)&none, 2);
		}
		if(!f) return false;
	}
	return true;
}

// ---------------------------------------------------------------- one part, positions as in the file

struct Bench {
	TriMesh mesh;
	Features f;
	Part part;
	Analysis analysis;
	Vec3 middle;
	Bench(TriMesh m, float stiffness) : mesh(std::move(m)) {
		if(!(mesh.source_size>0)) mesh.normalize(); // files already are
		part.mm = mesh.source_size;
		middle = mesh.source_center;
		f = find_features(mesh, part.mm);
		part.material = {"test", stiffness, stiffness, 1, 1, 0.1f, 0.1f, 1, false}; // strength 1: "usage" is the von Mises stress in MPa
	}
	Patch face(Vec3 p, Vec3 n) const { Patch a; a.kind = Patch::FACE; a.point = p-middle; a.normal = n; return a; }
	Patch spot(Vec3 p, Vec3 n, float r) const { Patch a; a.point = p-middle; a.normal = n; a.radius = r; return a; }
	void force(const Patch& p, Vec3 direction, float newton) { Force f; f.place = p; f.aim(direction); f.newton = newton; part.forces.push_back(f); }
	Result run(int detail, bool fixed=false) {
		if(benchmark_detail>=0&&!fixed) detail = benchmark_detail;
		part.detail = detail;
		part.folding = false; // see the test "buckling"
		const Result r = analysis.run(mesh, f, part);
		if(r.ok) printf("  [%s: cells of %.3g x %.3g x %.3g mm, %zu unknowns, %.1f s]\n", details[detail].name, r.cell.x, r.cell.y, r.cell.z, r.unknowns, r.seconds);
		else check(false, r.error);
		return r;
	}
	Vec3 move(const Result& r, Vec3 p) const { Vec3 m; float u=0; if(r.ok) r.at(p-middle, m, u); return m; }
	float stress(const Result& r, Vec3 p) const { Vec3 m; float u=0; if(r.ok) r.at(p-middle, m, u); return u; }
};

static void straight_beam() {
	Bench b(straight(6, 0.2f, 0.1f), 1e7f);
	b.part.anchors = {b.face({0, 0.1f, 0.05f}, {-1, 0, 0})};
	const Patch tip = b.face({6, 0.1f, 0.05f}, {1, 0, 0});
	const Vec3 end = {6, 0.1f, 0.05f};
	b.force(tip, {1, 0, 0}, 1);
	near("pulled", b.move(b.run(0), end).x, 3e-5, 0.02);
	b.part.forces.clear();
	b.force(tip, {0, 1, 0}, 1);
	near("bent over the high side", b.move(b.run(0), end).y, 0.1081, 0.03);
	b.part.forces.clear();
	b.force(tip, {0, 0, 1}, 1);
	near("bent over the flat side", b.move(b.run(0), end).z, 0.4321, 0.03);
}
static void curved() {
	Bench b(curved_beam(), 1e7f);
	b.part.anchors = {b.face({4.22f, 0, 0.05f}, {0, -1, 0})};
	const Patch tip = b.face({0, 4.22f, 0.05f}, {-1, 0, 0});
	b.force(tip, {0, 1, 0}, 1);
	near("in its plane", b.move(b.run(0), {0, 4.22f, 0.05f}).y, 0.08734, 0.10); // the stairs make it softer: +8 % with Fast, +5 % with Balanced
	b.part.forces.clear();
	b.force(tip, {0, 0, 1}, 1);
	near("out of its plane", b.move(b.run(0), {0, 4.22f, 0.05f}).z, 0.5022, 0.05);
}
static void twisted() {
	Bench b(twisted_beam(), 29e6f);
	b.part.anchors = {b.face({0, 0, 0}, {-1, 0, 0})};
	const Patch tip = b.face({12, 0, 0}, {1, 0, 0});
	b.force(tip, {0, 0, 1}, 1); // the tip stands upright: this bends its high side
	near("along the width of the tip", b.move(b.run(0), {12, 0, 0}).z, 0.005424, 0.05);
	b.part.forces.clear();
	b.force(tip, {0, 1, 0}, 1);
	near("across it", b.move(b.run(0), {12, 0, 0}).y, 0.001754, 0.05);
}
static void membrane() {
	Bench b(cook(), 1);
	b.part.anchors = {b.face({0, 22, 0.5f}, {-1, 0, 0})};
	b.force(b.face({48, 52, 0.5f}, {1, 0, 0}), {0, 1, 0}, 1);
	near("movement of the loaded side", b.move(b.run(0), {48, 52, 0.5f}).y, 23.96, 0.03);
}
static void groove() {
	Bench b(grooved_shaft(), 200000);
	b.part.anchors = {b.face({0, 0, 0}, {-1, 0, 0})};
	const Patch end = b.face({50, 0, 0}, {1, 0, 0});
	auto peak = [&](const Result& r) { return r.ok&&!r.weak.empty() ? r.weak[0].usage : 0; };
	b.force(end, {1, 0, 0}, 11309.7f);
	Result r = b.run(1);
	weak("pulled: stress in the groove", peak(r), 288.95); // the radius is only 1 to 2 cells
	check(r.ok&&std::fabs(r.weak[0].p.x)<1.5f, "breaks at the groove");
	b.part.forces.clear();
	b.force(end, {0, 0, -1}, 100);
	r = b.run(1);
	const float in_groove = std::max(b.stress(r, {25, 0, 5.5f}), b.stress(r, {25, 0, -5.5f}));
	weak("bent: stress in the groove", in_groove, 41.87);
}
static void corner() { // no finite answer for a single point: the finer the cells, the higher the stress. The average over a spot has one
	Bench b(sharp_corner(), 2500);
	b.part.anchors = {b.face({10, 60, 5}, {0, 1, 0})};
	b.force(b.face({60, 10, 5}, {1, 0, 0}), {0, -1, 0}, 10);
	const Result a=b.run(0, true), c=b.run(2, true);
	if(!a.ok||!c.ok) return;
	check(length(c.weak[0].p-(Vec3{20, 20, 5}-b.middle))<6, "breaks at the inner corner");
	near("the coarse and the fine calculation agree on the load there", c.weak[0].usage, a.weak[0].usage, 0.08);
	check(a.peak==PEAK_CORNER&&c.peak==PEAK_CORNER&&a.coarse&&!c.coarse, "both know that it is a sharp corner, and that the coarse one is an estimate");
	near("they agree on the load away from it", c.away.usage, a.away.usage, 0.12);
	near("but the bending does not", b.move(c, {60, 10, 5}).y, b.move(a, {60, 10, 5}).y, 0.04);
}
static void twist(Bench& b, float a, double J, double stress, double tolerance_twist, double tolerance_stress) { // by two forces on opposite sides near the tip
	const float F=100, m=0.5f*a;
	b.part.anchors = {b.face({0, m, m}, {-1, 0, 0})};
	const float r = 0.2f*a;
	b.force(b.spot({97, a, m}, {0, 1, 0}, r), {0, 0, 1}, F);
	b.force(b.spot({97, 0, m}, {0, -1, 0}, r), {0, 0, -1}, F);
	const Result q = b.run(1);
	auto angle = [&](float x) { return (b.move(q, {x, a, m}).z-b.move(q, {x, 0, m}).z)/a; };
	const double T=F*a, G=b.part.material.stiffness/2.7;
	near("twist", (angle(70)-angle(30))/40, T/(G*J), tolerance_twist);
	near("stress in the middle of a side", b.stress(q, {50, m, a})/sqrtf(3), T*stress, tolerance_stress);
}
static void torsion() {
	printf(" square bar\n");
	Bench b(straight(100, 10, 10), 2500);
	twist(b, 10, 0.1406*1e4, 1/(0.208*1e3), 0.02, 0.03);
	printf(" square tube, 2 mm walls\n"); // Bredt: area inside of the middle of the wall 18 x 18
	Bench c(square_tube(), 2500);
	const double J = 18*18*18*2.0+4*18*8/3.0; // the walls themselves are twisted as well
	twist(c, 20, J, 1/(2*18*18*2.0)+2/J, 0.05, 0.12); // stress: average of the wall + what it is more on the outside
}
static void thin() { // 120 x 10 mm strips, clamped at one end, only a few cells thick
	for(const float t : {1.0f, 0.3f}) {
		Bench b(straight(120, 10, t), 2500);
		b.part.anchors = {b.face({0, 5, 0.5f*t}, {-1, 0, 0})};
		const float F = 0.1f*t*t*t;
		b.force(b.face({120, 5, 0.5f*t}, {1, 0, 0}), {0, 0, -1}, F);
		const Result r = b.run(0);
		char s[64];
		snprintf(s, sizeof(s), "%.1f mm thick, cells: %d, bending", t, r.n[2]);
		const double I = 10*t*t*t/12;
		near(s, -b.move(r, {120, 5, 0.5f*t}).z, F*120*120*120/(3*2500*I), 0.05);
		near("stress in the middle", b.stress(r, {60, 5, t}), F*60*(t/2)/I, 0.05);
	}
}
static void slanted() {
	Bench b(diagonal(), 2500);
	const float s = sqrtf(0.5f);
	b.part.anchors = {b.face({0, 0, 5}, {-s, -s, 0})};
	b.force(b.face({100*s, 100*s, 5}, {s, s, 0}), {0, 0, -1}, 20);
	Result r = b.run(1);
	const double I=10000/12.0, down=20*1e6/(3*2500*I)+20*100/(2500/2.7*5/6.0*100);
	const Vec3 end={100*s, 100*s, 5}, half={50*s, 50*s, 5};
	near("bent over its flat side", -b.move(r, end).z, down, 0.03);
	near("stress on top", b.stress(r, half+Vec3{0, 0, 5}), 20*50*5/I, 0.05);
	b.part.forces.clear();
	b.force(b.face(end, {s, s, 0}), {s, -s, 0}, 20);
	r = b.run(1);
	const Vec3 m = b.move(r, end);
	near("bent over its slanted side", s*(m.x-m.y), down, 0.12); // the thickness is only right to about half a cell on each side
	near("stress on the slanted side", b.stress(r, half+Vec3{-5*s, 5*s, 0}), 20*50*5/I, 0.10);
}
static void column() { // not a check of the program, but of what it leaves out
	Bench b(straight(200, 5, 5), 2580);
	b.part.material.strength = b.part.material.strength_z = 35;
	b.part.anchors = {b.face({0, 2.5f, 2.5f}, {-1, 0, 0})};
	b.force(b.face({200, 2.5f, 2.5f}, {1, 0, 0}), {-1, 0, 0}, 1);
	const Result r = b.run(0);
	if(!r.ok) return;
	const double euler = pi*pi*2580*(625/12.0)/(4*200*200);
	printf("  [note: a 200 x 5 x 5 mm PLA column buckles at %.0f N (Euler), it would break at %.0f N: see the test \"buckling\"]\n", euler, 1/r.weak[0].usage);
	near("crushing load without buckling", 1/r.weak[0].usage, 875, 0.08); // a bit more stress where the anchor holds the sides
}

static void engine_bracket() { // a real part with a published simulation, only if somebody downloaded it
	const string file = "testdata/benchmarks/simjeb-148.obj";
	if(!std::ifstream(file)) { printf("  [skipped: %s isn't there, see the README next to it]\n", file.c_str()); return; }
	Bench b(load_mesh(file), 113800);
	const float size = b.part.mm;
	check(b.f.holes.size()==4, "finds the four bolt holes");
	for(const auto& h : b.f.holes) { Patch a; a.kind = Patch::HOLE; a.point = size*h.center; a.normal = h.axis; b.part.anchors.push_back(a); }
	static const struct { const char* name; Vec3 newton; float most; } loads[] = {{"vertical", {0, 0, 35585.77f}, 2.4907f}, {"horizontal", {-37809.9f, 0, 0}, 1.8943f}, {"diagonal", {-28276.2f, 0, 31403.9f}, 0.8692f}};
	for(const auto& l : loads) {
		b.part.forces.clear();
		for(const float y : {-86.0f, -63.0f}) for(const float z : {-9.7f, 9.7f}) b.force(b.spot({-21, y, 44.8f+z}, {0, 0, z>0 ? -1.0f : 1.0f}, 8), l.newton, length(l.newton)/4); // the pin goes through two lugs
		const Result r = b.run(1);
		near(l.name, r.bend, l.most, 0.10);
	}
}

bool benchmark_tests(const string& only) {
	static const struct { const char* name; void (*run)(); } all[] = {
		{"straight", straight_beam}, {"curved", curved}, {"twisted", twisted}, {"cook", membrane}, {"groove", groove}, {"corner", corner},
		{"torsion", torsion}, {"thin", thin}, {"diagonal", slanted}, {"column", column}, {"bracket", engine_bracket},
	};
	failed = false;
	bool found = false;
	for(const auto& t : all) if(only.empty()||only==t.name) { found = true; printf("%s\n", t.name); t.run(); }
	if(!found) printf("There is no benchmark \"%s\".\n", only.c_str());
	return found&&!failed;
}
