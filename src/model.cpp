#include "model.hpp"
#include <algorithm>

static float round_off(float a) { return std::fabs(a-std::round(a))<2e-4f ? std::round(a)+0.0f : a; }
Vec3 angles_of(const Mat3& r) {
	const float d = 180/3.14159265f, s = std::clamp(-r.m[2][0], -1.0f, 1.0f);
	Vec3 a;
	a.y = std::asin(s)*d;
	if(std::fabs(s)<0.99999f) { a.x = std::atan2(r.m[2][1], r.m[2][2])*d; a.z = std::atan2(r.m[1][0], r.m[0][0])*d; }
	else { a.y = s>0 ? 90 : -90; a.x = 0; a.z = std::atan2(-r.m[0][1], r.m[1][1])*d; }
	return {round_off(a.x), round_off(a.y), round_off(a.z)};
}
Mat3 rotation_between(Vec3 a, Vec3 b) {
	a = (1/length(a))*a;
	b = (1/length(b))*b;
	Vec3 k = cross(a, b);
	const float c=dot(a, b), s=length(k);
	if(s<1e-6f) {
		if(c>0) return {};
		k = std::fabs(a.x)<0.8f ? cross(a, {1, 0, 0}) : cross(a, {0, 1, 0}); // half a turn about anything across
		k = (1/length(k))*k;
		return {{{2*k.x*k.x-1, 2*k.x*k.y, 2*k.x*k.z}, {2*k.x*k.y, 2*k.y*k.y-1, 2*k.y*k.z}, {2*k.x*k.z, 2*k.y*k.z, 2*k.z*k.z-1}}};
	}
	k = (1/s)*k;
	const float t = 1-c;
	return {{{t*k.x*k.x+c, t*k.x*k.y-s*k.z, t*k.x*k.z+s*k.y}, {t*k.x*k.y+s*k.z, t*k.y*k.y+c, t*k.y*k.z-s*k.x}, {t*k.x*k.z-s*k.y, t*k.y*k.z+s*k.x, t*k.z*k.z+c}}};
}

Frame Model::frame(float mm) const {
	Frame f;
	if(!file) return f;
	f.turned = true;
	f.turn = turn();
	f.shift = (mm/mesh.source_size)*(f.turn*file->mesh.source_center-mesh.source_center);
	return f;
}
std::shared_ptr<Model> turned(std::shared_ptr<const Model> model, Vec3 angles) {
	const std::shared_ptr<const Model> file = model->file ? model->file : model;
	if(angles.x==0&&angles.y==0&&angles.z==0) return std::make_shared<Model>(*file);
	auto m = std::make_shared<Model>();
	m->file = file;
	m->angles = angles;
	m->gcode = file->gcode;
	const Mat3 R = m->turn();
	m->mesh = file->mesh;
	for(Vec3& p : m->mesh.v) p = R*p;
	m->mesh.normalize();
	const float k = m->mesh.source_size; // compared with the one in the file
	const Vec3 middle = m->mesh.source_center;
	m->mesh.source_size = k*file->mesh.source_size;
	m->mesh.source_center = R*file->mesh.source_center+file->mesh.source_size*middle;
	m->features = file->features;
	for(auto& f : m->features.faces) { f.normal = R*f.normal; f.area /= k*k; }
	for(auto& h : m->features.holes) { h.center = (1/k)*(R*h.center-middle); h.axis = R*h.axis; h.radius /= k; }
	return m;
}
Part in_file(const Part& part, const Model& model) {
	Part p = part;
	if(!model.file) return p;
	p.frame = model.frame(part.mm);
	p.mm = part.mm/model.mesh.source_size*model.file->mesh.source_size;
	const Mat3 back = p.frame.turn.back();
	auto move = [&](Patch& a) { a.point = back*(a.point-p.frame.shift); a.normal = back*a.normal; };
	for(Patch& a : p.anchors) move(a);
	for(Force& f : p.forces) { move(f.place); f.aim(back*f.direction()); }
	return p;
}

std::vector<uint8_t> lines_outside(const GCode& g) {
	const size_t count = g.beads.size();
	std::vector<uint8_t> seen(count, 0);
	if(!count) return seen;
	auto level = [](const Bead& b) { return (int)std::lround((b.a.z+0.5f*b.height)*100); }; // bridges are thicker, but end at the same height
	std::vector<int> levels;
	float x0=1e30f, y0=1e30f, x1=-1e30f, y1=-1e30f;
	for(const Bead& b : g.beads) {
		levels.push_back(level(b));
		x0=std::min({x0, b.a.x, b.b.x}); x1=std::max({x1, b.a.x, b.b.x});
		y0=std::min({y0, b.a.y, b.b.y}); y1=std::max({y1, b.a.y, b.b.y});
	}
	std::sort(levels.begin(), levels.end());
	levels.erase(std::unique(levels.begin(), levels.end()), levels.end());
	const int layers = (int)levels.size();
	const float step = std::max(0.4f, std::sqrt((x1-x0+1)*(y1-y0+1)*layers/4e7f));
	const int nx=(int)((x1-x0)/step)+2, ny=(int)((y1-y0)/step)+2;
	const size_t area = (size_t)nx*ny;
	std::vector<std::vector<uint32_t>> in(layers);
	for(size_t i=0; i<count; i++) in[std::lower_bound(levels.begin(), levels.end(), level(g.beads[i]))-levels.begin()].push_back((uint32_t)i);
	std::vector<uint8_t> inside(area*layers);
	#pragma omp parallel for schedule(dynamic)
	for(int l=0; l<layers; l++) { // between an odd and an even crossing of the outer walls, in both directions
		uint8_t* const at = &inside[area*l];
		for(const uint32_t i : in[l]) {
			const Bead& b = g.beads[i];
			if(b.kind!=Bead::OUTER_WALL) continue;
			const float ax=(b.a.x-x0)/step, ay=(b.a.y-y0)/step, bx=(b.b.x-x0)/step, by=(b.b.y-y0)/step;
			for(int y=(int)std::ceil(std::min(ay, by)-0.5f); y+0.5f<std::max(ay, by); y++) {
				const int x = (int)std::ceil(ax+(y+0.5f-ay)/(by-ay)*(bx-ax)-0.5f);
				if(y>=0&&y<ny&&x<nx) at[std::max(x, 0)+(size_t)nx*y] ^= 1;
			}
			for(int x=(int)std::ceil(std::min(ax, bx)-0.5f); x+0.5f<std::max(ax, bx); x++) {
				const int y = (int)std::ceil(ay+(x+0.5f-ax)/(bx-ax)*(by-ay)-0.5f);
				if(x>=0&&x<nx&&y<ny) at[x+(size_t)nx*std::max(y, 0)] ^= 2;
			}
		}
		for(int y=0; y<ny; y++) for(int x=0; x<nx; x++) {
			const size_t c = x+(size_t)nx*y;
			if(x) at[c] ^= at[c-1]&1;
			if(y) at[c] ^= at[c-nx]&2;
		}
	}
	#pragma omp parallel for schedule(dynamic)
	for(int l=0; l<layers; l++) for(const uint32_t i : in[l]) {
		const Bead& b = g.beads[i];
		if(b.kind==Bead::OUTER_WALL||l==0||l==layers-1) { seen[i] = 1; continue; }
		const int parts = std::clamp((int)std::ceil(length(b.b-b.a)/step), 1, 2000);
		for(int k=0; k<=parts&&!seen[i]; k++) {
			const Vec3 p = b.a+((float)k/parts)*(b.b-b.a);
			const size_t c = std::clamp((int)((p.x-x0)/step), 0, nx-1)+(size_t)nx*std::clamp((int)((p.y-y0)/step), 0, ny-1);
			seen[i] = inside[area*(l+1)+c]!=3||inside[area*(l-1)+c]!=3;
		}
	}
	return seen;
}
