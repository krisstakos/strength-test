#include "peaks.hpp"
#include <algorithm>
#include <cmath>

static float distance(Vec3 p, Vec3 a, Vec3 b, Vec3 c) { // to a triangle
	const Vec3 ab=b-a, ac=c-a, ap=p-a;
	const float d1=dot(ab, ap), d2=dot(ac, ap);
	if(d1<=0&&d2<=0) return length(ap);
	const Vec3 bp=p-b;
	const float d3=dot(ab, bp), d4=dot(ac, bp);
	if(d3>=0&&d4<=d3) return length(bp);
	const float vc = d1*d4-d3*d2;
	if(vc<=0&&d1>=0&&d3<=0) return length(ap-(d1/std::max(d1-d3, 1e-20f))*ab);
	const Vec3 cp=p-c;
	const float d5=dot(ab, cp), d6=dot(ac, cp);
	if(d6>=0&&d5<=d6) return length(cp);
	const float vb = d5*d2-d1*d6;
	if(vb<=0&&d2>=0&&d6<=0) return length(ap-(d2/std::max(d2-d6, 1e-20f))*ac);
	const float va = d3*d6-d5*d4;
	if(va<=0&&d4>=d3&&d5>=d6) return length(bp-((d4-d3)/std::max((d4-d3)+(d5-d6), 1e-20f))*(c-b));
	const Vec3 n = cross(ab, ac);
	return std::fabs(dot(n, ap))/std::max(length(n), 1e-20f);
}

static bool crosses(Vec3 p, Vec3 q, Vec3 a, Vec3 b, Vec3 c) { // does the line from p to q go through the triangle? Models often consist of bodies that only stick into each other
	const Vec3 n = cross(b-a, c-a);
	const float s=dot(n, p-a), t=dot(n, q-a);
	if((s>0)==(t>0)||s==t) return false;
	const Vec3 x = p+(s/(s-t))*(q-p);
	return dot(n, cross(b-a, x-a))>=0&&dot(n, cross(c-b, x-b))>=0&&dot(n, cross(a-c, x-c))>=0;
}

SharpCorners::SharpCorners(const TriMesh& mesh, float mm, float spot, float reach) : spot_(spot) {
	lo_ = {1e30f, 1e30f, 1e30f};
	Vec3 hi = {-1e30f, -1e30f, -1e30f};
	for(size_t t=0; t+2<mesh.v.size(); t+=3) {
		const Vec3 a=mm*mesh.v[t], b=mm*mesh.v[t+1], c=mm*mesh.v[t+2], n=cross(b-a, c-a);
		const float l = length(n);
		if(!(l>1e-12f)) continue;
		v_.insert(v_.end(), {a, b, c});
		normal_.push_back((1/l)*n);
		for(const Vec3& p : {a, b, c}) { lo_ = {std::min(lo_.x, p.x), std::min(lo_.y, p.y), std::min(lo_.z, p.z)}; hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)}; }
	}
	size_ = std::max(reach, mm/100);
	lo_ = lo_-Vec3{size_, size_, size_};
	for(int a=0; a<3; a++) n_[a] = v_.empty() ? 1 : (int)(((a==0 ? hi.x-lo_.x : a==1 ? hi.y-lo_.y : hi.z-lo_.z)+size_)/size_)+1;
	first_.assign((size_t)n_[0]*n_[1]*n_[2]+1, 0);
	for(int round=0; round<2; round++) { // count, then fill
		for(uint32_t t=0; t<normal_.size(); t++) {
			const Vec3 a=v_[3*t], b=v_[3*t+1], c=v_[3*t+2];
			const Vec3 l={std::min({a.x, b.x, c.x}), std::min({a.y, b.y, c.y}), std::min({a.z, b.z, c.z})}, h={std::max({a.x, b.x, c.x}), std::max({a.y, b.y, c.y}), std::max({a.z, b.z, c.z})};
			auto box = [&](float x, float from, int n) { return std::clamp((int)std::floor((x-from)/size_), 0, n-1); };
			const int x0=box(l.x-reach, lo_.x, n_[0]), x1=box(h.x+reach, lo_.x, n_[0]), y0=box(l.y-reach, lo_.y, n_[1]), y1=box(h.y+reach, lo_.y, n_[1]), z0=box(l.z-reach, lo_.z, n_[2]), z1=box(h.z+reach, lo_.z, n_[2]);
			for(int z=z0; z<=z1; z++) for(int y=y0; y<=y1; y++) for(int x=x0; x<=x1; x++) {
				const Vec3 m = lo_+Vec3{(x+0.5f)*size_, (y+0.5f)*size_, (z+0.5f)*size_};
				if(distance(m, a, b, c)>reach+0.867f*size_) continue;
				const size_t q = x+(size_t)n_[0]*(y+(size_t)n_[1]*z);
				if(round==0) first_[q+1]++;
				else list_[first_[q]++] = t;
			}
		}
		if(round==0) { for(size_t q=1; q<first_.size(); q++) first_[q] += first_[q-1]; list_.resize(first_.back()); }
		else for(size_t q=first_.size()-1; q>0; q--) first_[q] = first_[q-1];
	}
	first_[0] = 0;
}

float SharpCorners::at(Vec3 p, float within, float& far) const {
	far = within;
	const int x=(int)std::floor((p.x-lo_.x)/size_), y=(int)std::floor((p.y-lo_.y)/size_), z=(int)std::floor((p.z-lo_.z)/size_);
	if(x<0||y<0||z<0||x>=n_[0]||y>=n_[1]||z>=n_[2]||v_.empty()) return 0;
	const size_t q = x+(size_t)n_[0]*(y+(size_t)n_[1]*z);
	struct Side { Vec3 n; float at, near; std::vector<uint32_t> t; }; // triangles of about the same plane
	std::vector<Side> sides;
	size_t total = 0;
	for(uint32_t l=first_[q]; l<first_[q+1]&&total<1500; l++) {
		const uint32_t t = list_[l];
		const float d = distance(p, v_[3*t], v_[3*t+1], v_[3*t+2]);
		if(d>within) continue;
		total++;
		const float at = dot(normal_[t], v_[3*t]);
		bool known = false;
		for(Side& s : sides) if(dot(s.n, normal_[t])>0.985f&&std::fabs(dot(s.n, v_[3*t]-p)-(s.at-dot(s.n, p)))<0.3f*spot_) { s.near = std::min(s.near, d); if(s.t.size()<40) s.t.push_back(t); known = true; break; }
		if(!known) { if(sides.size()>=60) break; sides.push_back({normal_[t], at, d, {t}}); }
	}
	float turn = 0;
	auto before = [&](const Side& a, const Side& b) { float h=-1e30f; for(uint32_t t : a.t) for(int i=0; i<3; i++) h = std::max(h, dot(b.n, v_[3*t+i])-b.at); return h; }; // how far a rises over the plane of b
	auto apart = [&](const Side& a, const Side& b) { float d=1e30f; for(uint32_t t : a.t) for(uint32_t u : b.t) for(int i=0; i<3; i++) { d = std::min(d, distance(v_[3*t+i], v_[3*u], v_[3*u+1], v_[3*u+2])); d = std::min(d, distance(v_[3*u+i], v_[3*t], v_[3*t+1], v_[3*t+2])); if(crosses(v_[3*t+i], v_[3*t+(i+1)%3], v_[3*u], v_[3*u+1], v_[3*u+2])||crosses(v_[3*u+i], v_[3*u+(i+1)%3], v_[3*t], v_[3*t+1], v_[3*t+2])) return 0.0f; } return d; };
	for(size_t i=0; i<sides.size(); i++) for(size_t j=i+1; j<sides.size(); j++) {
		const Side &a=sides[i], &b=sides[j];
		const float c = dot(a.n, b.n);
		if(c>0.78f||c<-0.88f) continue;                                   // turns by less than 39 degrees, or two sides of a slit
		if(before(a, b)<0.8f*spot_||before(b, a)<0.8f*spot_) continue;    // an outer edge, or only a small step: layers, stairs
		const float degrees = std::acos(std::clamp(c, -1.0f, 1.0f))*57.29578f;
		if(degrees<=turn) continue;
		if(apart(a, b)>=0.5f*spot_) continue;                                 // a real rounding between them
		turn = degrees;
		far = std::max(a.near, b.near);
	}
	return turn;
}

float corner_power(float degrees) {
	static const float known[][2] = {{0, 0}, {30, 0.248f}, {45, 0.326f}, {60, 0.384f}, {90, 0.4555f}, {120, 0.4878f}, {135, 0.4950f}, {180, 0.5f}};
	for(int i=1; i<8; i++) if(degrees<=known[i][0]) { const float t = (degrees-known[i-1][0])/(known[i][0]-known[i-1][0]); return known[i-1][1]+t*(known[i][1]-known[i-1][1]); }
	return 0.5f;
}
