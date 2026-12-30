#include "setup.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>

using std::string;
static const char* const header = "strength-test setup 1";

template<class F> static void visit(Patch& p, F&& field) {
	int kind = p.kind;
	field("place", kind);
	p.kind = (Patch::Kind)std::clamp(kind, 0, 2);
	field("x", p.point.x); field("y", p.point.y); field("z", p.point.z);
	field("nx", p.normal.x); field("ny", p.normal.y); field("nz", p.normal.z); field("radius", p.radius);
}
template<class F> static void visit_anchor(Patch& p, F&& field) { visit(p, field); field("mount", p.mount); field("mount_stiffness", p.firm); }
template<class F> static void visit(Force& f, F&& field) { visit(f.place, field); field("newton", f.newton); field("turn", f.turn); field("tilt", f.tilt); }
template<class F> static void visit(Setup& a, F&& field) {
	Part& p = a.part;
	field("model", a.model); field("example", a.example); field("up_axis", a.up_axis); field("turn_x", a.angles.x); field("turn_y", a.angles.y); field("turn_z", a.angles.z); field("unit_mm", a.unit_mm);
	field("center_x", a.model_center.x); field("center_y", a.model_center.y); field("center_z", a.model_center.z);
	field("length_mm", p.mm); field("material", a.material);
	field("stiffness", p.material.stiffness); field("stiffness_z", p.material.stiffness_z);
	field("strength", p.material.strength); field("strength_z", p.material.strength_z);
	field("stretch", p.material.stretch); field("stretch_z", p.material.stretch_z);
	field("density", p.material.density); field("printed", p.material.printed);
	field("layers_x", p.layers.x); field("layers_y", p.layers.y); field("layers_z", p.layers.z); field("infill", p.infill); field("infill_pattern", p.pattern); field("real_pockets", p.pockets); field("wall", p.wall); field("layer_height", p.layer); field("line_width", p.line); field("detail", p.detail); field("gpu", p.gpu); field("folding", p.folding); field("printed_lines", a.lines);
	field("camera_rx", a.rx); field("camera_ry", a.ry); field("camera_zoom", a.zoom);
	field("camera_x", a.focus.x); field("camera_y", a.focus.y); field("camera_z", a.focus.z);
}
struct Writer {
	string out;
	void operator()(const char* key, const string& v) { out += string(key)+" "+v+"\n"; }
	void operator()(const char* key, float v) { char b[48]; snprintf(b, sizeof(b), "%.9g", v); (*this)(key, string(b)); }
	void operator()(const char* key, int v) { (*this)(key, std::to_string(v)); }
	void operator()(const char* key, bool v) { (*this)(key, string(v ? "1" : "0")); }
};
struct Reader { // sets the one field that is called key
	const string &key, &value;
	void operator()(const char* k, string& v) const { if(key==k) v = value; }
	void operator()(const char* k, float& v) const { if(key==k) { const float x = strtof(value.c_str(), nullptr); if(std::isfinite(x)) v = x; } }
	void operator()(const char* k, int& v) const { if(key==k) v = atoi(value.c_str()); }
	void operator()(const char* k, bool& v) const { if(key==k) v = atoi(value.c_str())!=0; }
};

string write_setup(const Setup& setup) {
	Setup a = setup;
	Writer w;
	w.out = string(header)+"\n";
	visit(a, w);
	for(Patch& p : a.part.anchors) { w.out += "anchor\n"; visit_anchor(p, w); }
	for(Force& f : a.part.forces) { w.out += "force\n"; visit(f, w); }
	return w.out;
}
static void repair(Patch& p) { // files can be edited by hand
	const float l = length(p.normal);
	if(!(fabsf(l-1)<1e-3f)) p.normal = l>1e-3f ? (1/l)*p.normal : Vec3{0, 0, 1};
	p.radius = std::clamp(p.radius, 0.05f, 10000.0f);
	p.mount = std::clamp(p.mount, 0, mount_count-1);
	p.firm = std::clamp(p.firm, 0.001f, 1e6f);
}
Setup read_setup(const string& text) {
	std::istringstream in(text);
	string line;
	if(!std::getline(in, line)||line.rfind(header, 0)!=0) throw std::runtime_error("This is not a strength-test setup.");
	Setup a;
	enum { GENERAL, ANCHOR, FORCE } part = GENERAL;
	while(std::getline(in, line)) {
		if(!line.empty()&&line.back()=='\r') line.pop_back();
		const size_t k = line.find(' ');
		const string key=line.substr(0, k), value=k==string::npos ? "" : line.substr(k+1);
		if(key=="anchor") { a.part.anchors.push_back({}); part = ANCHOR; continue; }
		if(key=="force") { a.part.forces.push_back({}); part = FORCE; continue; }
		const Reader r = {key, value};
		if(part==GENERAL) visit(a, r);
		else if(part==ANCHOR) visit_anchor(a.part.anchors.back(), r);
		else visit(a.part.forces.back(), r);
	}
	Part& p = a.part;
	Material& m = p.material;
	m.name = "Custom";
	for(int i=0; i<material_count; i++) if(a.material==materials[i].name) m.name = materials[i].name;
	m.stiffness = std::clamp(m.stiffness, 1.0f, 1e6f); m.stiffness_z = std::clamp(m.stiffness_z, 0.3f*m.stiffness, 1.5f*m.stiffness);
	m.strength = std::clamp(m.strength, 0.1f, 1e4f); m.strength_z = std::clamp(m.strength_z, 0.1f, 1e4f);
	m.stretch = std::clamp(m.stretch, 0.001f, 20.0f); m.stretch_z = std::clamp(m.stretch_z, 0.001f, 20.0f);
	m.density = std::clamp(m.density, 0.01f, 30.0f);
	p.mm = std::clamp(p.mm, 0.1f, 1e5f);
	{ const float l = length(p.layers); if(!(std::fabs(l-1)<1e-3f)) p.layers = l>1e-3f&&l<1e6f ? (1/l)*p.layers : Vec3{0, 0, 1}; }
	for(float* q : {&a.angles.x, &a.angles.y, &a.angles.z}) *q = std::isfinite(*q) ? std::clamp(*q, -360.0f, 360.0f) : 0;
	p.infill = std::clamp(p.infill, 0.05f, 1.0f);
	p.pattern = std::clamp(p.pattern, 0, PATTERN_COUNT-1);
	p.line = std::clamp(p.line, 0.05f, 5.0f);
	p.layer = std::clamp(p.layer, 0.02f, 5.0f);
	p.wall = std::clamp(p.wall, 0.1f, 100.0f);
	p.detail = std::clamp(p.detail, 0, detail_count-1);
	a.example = std::clamp(a.example, 0, SHAPE_COUNT-1);
	a.up_axis = std::clamp(a.up_axis, 0, 1);
	for(Patch& q : p.anchors) repair(q);
	for(Force& f : p.forces) { repair(f.place); f.newton = std::clamp(f.newton, 0.0f, 1e7f); }
	return a;
}
static void write_file(const string& path, const string& text) { // in one go
	std::error_code ec;
	std::filesystem::create_directories(std::filesystem::path(path).parent_path(), ec);
	const string part = path+".part";
	{
		std::ofstream f(part, std::ios::binary);
		f << text;
		if(!f.flush()) throw std::runtime_error("Can't write to "+path);
	}
	std::filesystem::rename(part, path, ec);
	if(ec) throw std::runtime_error("Can't write to "+path);
}
void save_setup(const string& path, const Setup& setup) { write_file(path, write_setup(setup)); }
void save_settings(const string& path, const Settings& settings) { write_file(path, string("calculate_on_every_change ")+(settings.automatic ? "1" : "0")+"\n"); }
Settings load_settings(const string& path) {
	Settings s;
	std::ifstream f(path);
	string key, value;
	while(f >> key >> value) if(key=="calculate_on_every_change") s.automatic = value!="0";
	return s;
}
Setup load_setup(const string& path) {
	std::ifstream f(path, std::ios::binary);
	if(!f) throw std::runtime_error("Can't open the file.");
	std::ostringstream s;
	s << f.rdbuf();
	return read_setup(s.str());
}
