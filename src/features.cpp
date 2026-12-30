#include "features.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <unordered_map>

using std::vector;

static Vec3 unit(Vec3 a) { const float l = length(a); return l>0 ? (1.0f/l)*a : Vec3{0, 0, 0}; }

Features find_features(const TriMesh& mesh, float mm) {
	Features out;
	const vector<Vec3>& p = mesh.v;
	const uint32_t nt = (uint32_t)(p.size()/3);
	out.face_of.assign(nt, -1);
	if(nt==0||nt>1500000||!(mm>0)) return out;
	vector<uint32_t> id(p.size()); // corners that share a position get the same number
	vector<Vec3> at;
	{
		std::unordered_map<uint64_t, uint32_t> known;
		known.reserve(p.size()/4);
		auto grid = [](float x) { return (uint64_t)((x+0.6f)*1000000.0f+0.5f)&0x1FFFFF; };
		for(size_t i=0; i<p.size(); i++) {
			const auto r = known.emplace(grid(p[i].x)<<42|grid(p[i].y)<<21|grid(p[i].z), (uint32_t)at.size());
			if(r.second) at.push_back(p[i]);
			id[i] = r.first->second;
		}
	}
	double volume = 0;
	vector<Vec3> normal(nt); // length = 2x area
	std::unordered_map<uint64_t, uint32_t> edges; // directed edge -> triangle
	edges.reserve(p.size());
	auto key = [](uint32_t a, uint32_t b) { return (uint64_t)a<<32|b; };
	for(uint32_t t=0; t<nt; t++) {
		normal[t] = cross(p[3*t+1]-p[3*t], p[3*t+2]-p[3*t]);
		volume += dot(p[3*t], cross(p[3*t+1], p[3*t+2]));
		for(int k=0; k<3; k++) edges[key(id[3*t+k], id[3*t+(k+1)%3])] = t;
	}
	out.outward = volume<0 ? -1.0f : 1.0f;
	auto across = [&](uint32_t t, int k) { // triangle on the other side of edge k
		const auto e = edges.find(key(id[3*t+(k+1)%3], id[3*t+k]));
		return e==edges.end() ? UINT32_MAX : e->second;
	};
	vector<uint32_t> order(nt); // flat surfaces: grow from the largest triangles
	for(uint32_t t=0; t<nt; t++) order[t] = t;
	std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) { return dot(normal[a], normal[a])>dot(normal[b], normal[b]); });
	const float flat = std::max(2e-5f, 0.05f/mm); // 0.05 mm
	vector<uint8_t> in_wall(nt, 0);
	for(const uint32_t seed : order) {
		if(out.face_of[seed]>=0) continue;
		const Vec3 n = unit(normal[seed]);
		if(length(n)==0) break;
		const int32_t r = (int32_t)out.faces.size();
		vector<uint32_t> part{seed};
		out.face_of[seed] = r;
		float area = 0;
		for(size_t i=0; i<part.size(); i++) {
			const uint32_t t = part[i];
			area += 0.5f*length(normal[t]);
			for(int k=0; k<3; k++) {
				const uint32_t o = across(t, k);
				if(o==UINT32_MAX||out.face_of[o]>=0) continue;
				if(length(normal[o])>1e-9f&&dot(unit(normal[o]), n)<0.999f) continue;
				bool on_plane = true;
				for(int c=0; c<3; c++) on_plane = on_plane&&std::fabs(dot(p[3*o+c]-p[3*seed], n))<flat;
				if(!on_plane) continue;
				out.face_of[o] = r;
				part.push_back(o);
			}
		}
		out.faces.push_back({out.outward*n, area});
		if(area*mm*mm<4||out.holes.size()>=200) continue;
		// outlines: edges whose other side is not in the surface; holes run the other way around than the outer edge
		std::unordered_multimap<uint32_t, std::pair<uint32_t, uint32_t>> next; // corner -> next corner, triangle on the other side
		for(const uint32_t t : part) for(int k=0; k<3; k++) {
			const uint32_t o = across(t, k);
			if(o==UINT32_MAX||out.face_of[o]!=r) next.emplace(id[3*t+k], std::make_pair(id[3*t+(k+1)%3], o));
		}
		while(!next.empty()) {
			auto e = next.begin();
			const uint32_t first = e->first;
			vector<Vec3> loop;
			vector<uint32_t> beyond;
			uint32_t here = first;
			do {
				loop.push_back(at[here]);
				if(e->second.second!=UINT32_MAX) beyond.push_back(e->second.second);
				here = e->second.first;
				next.erase(e);
				e = next.find(here);
			} while(here!=first&&e!=next.end());
			if(here!=first||loop.size()<8) continue;
			float turn = 0;
			for(size_t i=1; i+1<loop.size(); i++) turn += 0.5f*dot(cross(loop[i]-loop[0], loop[i+1]-loop[0]), n);
			if(turn>=0) continue;
			// middle: weighted with the edge lengths, so uneven spacing does no harm
			Vec3 c;
			float total = 0;
			for(size_t i=0; i<loop.size(); i++) { const Vec3 q=loop[(i+1)%loop.size()]; const float l=length(q-loop[i]); c = c+(0.5f*l)*(loop[i]+q); total += l; }
			c = (1.0f/total)*c;
			float lo=1e30f, hi=0;
			for(const Vec3& q : loop) { lo = std::min(lo, length(q-c)); hi = std::max(hi, length(q-c)); }
			if(hi>1.06f*lo||2*hi*mm<1.5f||2*hi*mm>60) continue;
			Features::Hole h;
			h.center = c;
			h.axis = out.outward*n;
			h.radius = hi;
			auto is_wall = [&](uint32_t t) { // on the cylinder, facing its axis
				const Vec3 w = unit(normal[t]);
				if(std::fabs(dot(w, n))>0.1f) return false;
				for(int k=0; k<3; k++) {
					const Vec3 d=p[3*t+k]-c, radial=d-dot(d, n)*n;
					if(std::fabs(length(radial)-hi)>0.06f*hi+flat) return false;
					if(out.outward*dot(radial, w)>0) return false; // a peg, not a hole
				}
				return true;
			};
			bool known = false;
			for(const uint32_t t : beyond) if(is_wall(t)) { if(in_wall[t]) known = true; else { in_wall[t] = 1; h.wall.push_back(t); } }
			if(known) for(const uint32_t t : h.wall) in_wall[t] = 0;
			if(known||h.wall.empty()) continue; // the other end of the same hole, or no straight wall
			for(size_t i=0; i<h.wall.size(); i++) for(int k=0; k<3; k++) {
				const uint32_t o = across(h.wall[i], k);
				if(o!=UINT32_MAX&&!in_wall[o]&&is_wall(o)) { in_wall[o] = 1; h.wall.push_back(o); }
			}
			float lo_t=1e30f, hi_t=-1e30f; // middle of its depth
			for(const uint32_t t : h.wall) for(int k=0; k<3; k++) { const float x = dot(p[3*t+k]-c, h.axis); lo_t = std::min(lo_t, x); hi_t = std::max(hi_t, x); }
			h.center = c+(0.5f*(lo_t+hi_t))*h.axis;
			out.holes.push_back(h);
		}
	}
	return out;
}

static float distance_to_triangle(Vec3 q, const Vec3* t) {
	const Vec3 n = unit(cross(t[1]-t[0], t[2]-t[0]));
	bool inside = true;
	float best = 1e30f;
	for(int k=0; k<3; k++) {
		const Vec3 a=t[k], e=t[(k+1)%3]-a;
		if(dot(cross(n, e), q-a)<0) inside = false;
		const float l=dot(e, e), s=l>0 ? std::clamp(dot(q-a, e)/l, 0.0f, 1.0f) : 0;
		best = std::min(best, length(q-a-s*e));
	}
	return inside ? std::fabs(dot(q-t[0], n)) : best;
}

int hole_at(const TriMesh& mesh, const Features& f, float mm, Vec3 point) {
	const Vec3 q = (1.0f/mm)*point;
	int best = -1;
	float nearest = 1e30f;
	for(int i=0; i<(int)f.holes.size(); i++) {
		float d = length(q-f.holes[i].center);
		for(const uint32_t t : f.holes[i].wall) d = std::min(d, distance_to_triangle(q, &mesh.v[3*t]));
		if(d<nearest) { nearest = d; best = i; }
	}
	return best;
}

vector<PatchTriangle> cover(const TriMesh& mesh, const Features& f, float mm, const Patch& patch, float step) {
	vector<PatchTriangle> out;
	const uint32_t nt = (uint32_t)mesh.triangles();
	const Vec3 q = (1.0f/mm)*patch.point;
	const float r = patch.radius;
	if(patch.kind==Patch::SPOT) step = std::min(step, 0.34f*r);
	const std::function<void(Vec3, Vec3, Vec3, Vec3)> split = [&](Vec3 a, Vec3 b, Vec3 c, Vec3 n) { // in mm
		if(patch.kind==Patch::SPOT) {
			const Vec3 t[3] = {a, b, c};
			if(distance_to_triangle(patch.point, t)>r) return;
		}
		const float ab=length(b-a), bc=length(c-b), ca=length(a-c), l=std::max({ab, bc, ca});
		if(l>step&&out.size()<400000) {
			if(l==ab) { const Vec3 m=0.5f*(a+b); split(a, m, c, n); split(m, b, c, n); }
			else if(l==bc) { const Vec3 m=0.5f*(b+c); split(a, b, m, n); split(a, m, c, n); }
			else { const Vec3 m=0.5f*(c+a); split(a, b, m, n); split(m, b, c, n); }
			return;
		}
		if(patch.kind==Patch::SPOT&&length((1.0f/3)*(a+b+c)-patch.point)>r) return;
		out.push_back({{a, b, c}, n});
	};
	auto add = [&](uint32_t t) {
		const Vec3 a=mm*mesh.v[3*t], b=mm*mesh.v[3*t+1], c=mm*mesh.v[3*t+2];
		const Vec3 n = f.outward*unit(cross(b-a, c-a));
		if(length(n)==0) return;
		if(patch.kind==Patch::SPOT&&dot(n, patch.normal)<0.3f) return;
		split(a, b, c, n);
	};
	if(patch.kind==Patch::HOLE) {
		const int h = hole_at(mesh, f, mm, patch.point);
		if(h>=0) for(const uint32_t t : f.holes[h].wall) add(t);
	} else if(patch.kind==Patch::FACE) { // the flat surface below the point
		uint32_t best = UINT32_MAX;
		float nearest = 1e30f;
		for(uint32_t t=0; t<nt; t++) {
			const Vec3 n = f.outward*unit(cross(mesh.v[3*t+1]-mesh.v[3*t], mesh.v[3*t+2]-mesh.v[3*t]));
			if(dot(n, patch.normal)<0.7f) continue;
			const float d = distance_to_triangle(q, &mesh.v[3*t]);
			if(d<nearest) { nearest = d; best = t; }
		}
		if(best!=UINT32_MAX&&f.face_of[best]>=0) { for(uint32_t t=0; t<nt; t++) if(f.face_of[t]==f.face_of[best]) add(t); }
		else if(best!=UINT32_MAX) add(best);
	} else for(uint32_t t=0; t<nt; t++) add(t);
	return out;
}

bool hit(const TriMesh& mesh, Vec3 o, Vec3 d, float& distance, uint32_t& triangle) {
	distance = 1e30f;
	for(uint32_t t=0; t<mesh.triangles(); t++) {
		const Vec3 a=mesh.v[3*t], e1=mesh.v[3*t+1]-a, e2=mesh.v[3*t+2]-a, h=cross(d, e2);
		const float k = dot(e1, h);
		if(std::fabs(k)<1e-14f) continue;
		const Vec3 s=o-a, q=cross(s, e1);
		const float u=dot(s, h)/k, v=dot(d, q)/k, l=dot(e2, q)/k;
		if(u>=0&&v>=0&&u+v<=1&&l>0&&l<distance) { distance = l; triangle = t; }
	}
	return distance<1e30f;
}
