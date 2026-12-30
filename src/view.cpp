#define GL_GLEXT_PROTOTYPES
#include "view.hpp"
#include "model.hpp"
#include <GL/gl.h>
#include <GL/glext.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>

using std::vector;
static const float half_view = 0.30f; // tan of half of the vertical viewing angle

void Camera::axes(Vec3& right, Vec3& up, Vec3& toward) const {
	toward = {cosf(ry)*cosf(rx), cosf(ry)*sinf(rx), sinf(ry)};
	right = {-sinf(rx), cosf(rx), 0};
	up = cross(toward, right);
}
static float distance_of(const Camera& c) { return 2.45f*c.size/c.zoom*std::max(1.0f, 1.25f*c.view.h/std::max(c.view.w, 1.0f)); }
Vec3 Camera::eye() const { Vec3 r, u, t; axes(r, u, t); return focus+distance_of(*this)*t; }
float Camera::mm_per_pixel() const { return 2*half_view*distance_of(*this)/view.h; }
bool Camera::project(Vec3 p, float& x, float& y) const {
	Vec3 r, u, t;
	axes(r, u, t);
	const Vec3 d = p-eye();
	const float z = -dot(d, t);
	if(z<0.01f*size) return false;
	const float k = 0.5f*view.h/(half_view*z);
	x = view.x+0.5f*view.w+k*dot(d, r);
	y = view.y+0.5f*view.h-k*dot(d, u);
	return true;
}
void Camera::ray(float x, float y, Vec3& o, Vec3& d) const {
	Vec3 r, u, t;
	axes(r, u, t);
	const float k = 2*half_view/view.h;
	o = eye();
	d = (k*(x-view.x-0.5f*view.w))*r-(k*(y-view.y-0.5f*view.h))*u-t;
	d = (1/length(d))*d;
}
void Camera::orbit(float dx, float dy) {
	turning_ = false;
	rx -= 0.006f*dx;
	ry = std::clamp(ry+0.006f*dy, -1.5707f, 1.5707f);
}
void Camera::pan(float dx, float dy) {
	Vec3 r, u, t;
	axes(r, u, t);
	focus = focus-(dx*mm_per_pixel())*r+(dy*mm_per_pixel())*u;
}
void Camera::look_from(Vec3 d) {
	d = (1/length(d))*d;
	turning_ = true;
	to_ry_ = asinf(std::clamp(d.z, -1.0f, 1.0f));
	to_ry_ = std::clamp(to_ry_, -1.5707f, 1.5707f);
	to_rx_ = hypotf(d.x, d.y)>1e-3f ? atan2f(d.y, d.x) : std::round(rx/1.5707963f)*1.5707963f;
	while(to_rx_-rx>3.14159265f) to_rx_ -= 6.2831853f;
	while(to_rx_-rx<-3.14159265f) to_rx_ += 6.2831853f;
}
void Camera::animate(float seconds) {
	if(!turning_) return;
	const float k = 1-expf(-12*std::min(seconds, 0.1f));
	rx += k*(to_rx_-rx);
	ry += k*(to_ry_-ry);
	if(fabsf(rx-to_rx_)+fabsf(ry-to_ry_)<0.002f) { rx=to_rx_; ry=to_ry_; turning_=false; }
}
void Camera::matrix(float m[16]) const {
	Vec3 r, u, t;
	axes(r, u, t);
	const Vec3 e = eye();
	const float far=distance_of(*this)+6*size+length(focus), near=std::max(0.02f*distance_of(*this), 1e-3f*size), sy=1/half_view, sx=sy*view.h/view.w;
	const float a=-(far+near)/(far-near), b=-2*far*near/(far-near);
	const Vec3 row[4] = {sx*r, sy*u, a*t, -1.0f*t};
	const float last[4] = {-sx*dot(r, e), -sy*dot(u, e), -a*dot(t, e)+b, dot(t, e)};
	for(int i=0; i<4; i++) { m[i]=row[i].x; m[4+i]=row[i].y; m[8+i]=row[i].z; m[12+i]=last[i]; }
}

static const char* const vertex_code = R"(#version 330 core
layout(location=0) in vec3 position;
layout(location=1) in vec3 normal;
layout(location=2) in vec3 move;
layout(location=3) in vec2 value; // share of the strength, brightness
uniform mat4 view;
uniform float exaggerate;
out vec3 n, at, moved;
out vec2 v;
void main() {
	n = normal; at = position; v = value;
	moved = move;
	gl_Position = view*vec4(position+exaggerate*move, 1);
})";
static const char* const fragment_code = R"(#version 330 core
in vec3 n, at, moved;
in vec2 v;
uniform vec3 toward, right, up;
uniform vec4 plain;    // alpha 0: color scale
uniform vec2 scale;    // factor for the share of the strength and for the bending
uniform vec4 cut;      // hide where dot(at, cut.xyz) > cut.w
uniform vec4 layers;   // direction, lines per mm; 0: off
uniform float layer_start;
uniform bool cracks;
uniform bool flat_light;
uniform vec4 circle;   // hide what is farther away from here; radius 0: off
out vec4 color;
vec3 ramp(float s) { // the same as in main.cpp
	const float at[7] = float[7](0.0, 0.10, 0.26, 0.44, 0.60, 0.80, 1.0);
	const vec3 c[7] = vec3[7](vec3(0.60, 0.66, 0.74), vec3(0.42, 0.55, 0.85), vec3(0.12, 0.36, 1.0), vec3(0.0, 0.82, 0.95), vec3(0.15, 0.88, 0.25), vec3(1.0, 0.88, 0.05), vec3(1.0, 0.13, 0.06));
	for(int i=1; i<7; i++) if(s<at[i]) return mix(c[i-1], c[i], (s-at[i-1])/(at[i]-at[i-1]));
	return c[6];
}
void main() {
	if(dot(at, cut.xyz)>cut.w||(circle.w>0.0&&distance(at, circle.xyz)>circle.w)) discard;
	vec3 m = normalize(n);
	if(dot(m, toward)<0.0) m = -m;
	float light = flat_light ? 0.95 : 0.38+0.50*max(dot(m, normalize(toward+0.5*up-0.45*right)), 0.0)+0.17*max(dot(m, up), 0.0);
	vec3 c = plain.a>0.0 ? plain.rgb : ramp(v.x*scale.x+length(moved)*scale.y);
	if(cracks&&v.x>1.15) c = vec3(0.07, 0.03, 0.03);
	if(layers.w>0.0) { // too fine to see from here: every 5th, every 25th...
		float s = (dot(at, layers.xyz)-layer_start)*layers.w, w = fwidth(s), deep = 0.30;
		for(int i=0; i<4&&w>0.30; i++) { s *= 0.2; w *= 0.2; deep = 0.20; }
		float d = min(fract(s), 1.0-fract(s));
		if(w<0.30) c *= 1.0-deep*(1.0-smoothstep(0.06, 0.12+1.2*w, d));
	}
	color = vec4(c*light*v.y, plain.a>0.0 ? plain.a : 1.0);
})";

static unsigned compile(unsigned type, const char* code) {
	const unsigned s = glCreateShader(type);
	glShaderSource(s, 1, &code, nullptr);
	glCompileShader(s);
	int ok = 0;
	glGetShaderiv(s, GL_COMPILE_STATUS, &ok);
	if(!ok) { char log[2000]; glGetShaderInfoLog(s, sizeof(log), nullptr, log); throw std::runtime_error(std::string("Shader: ")+log); }
	return s;
}
void Renderer::init() {
	program_ = glCreateProgram();
	const unsigned v=compile(GL_VERTEX_SHADER, vertex_code), f=compile(GL_FRAGMENT_SHADER, fragment_code);
	glAttachShader(program_, v);
	glAttachShader(program_, f);
	glLinkProgram(program_);
	int ok = 0;
	glGetProgramiv(program_, GL_LINK_STATUS, &ok);
	if(!ok) throw std::runtime_error("The shaders don't link.");
	glDeleteShader(v);
	glDeleteShader(f);
	for(Buffer* b : {&model_, &cells_, &slice_, &marks_, &lines_}) {
		glGenVertexArrays(1, &b->vao);
		glGenBuffers(1, &b->vbo);
		glBindVertexArray(b->vao);
		glBindBuffer(GL_ARRAY_BUFFER, b->vbo);
		static const int sizes[4]={3, 3, 3, 2};
		size_t offset = 0;
		for(int i=0; i<4; i++) {
			glEnableVertexAttribArray(i);
			glVertexAttribPointer(i, sizes[i], GL_FLOAT, GL_FALSE, 11*sizeof(float), (void*)offset);
			offset += sizes[i]*sizeof(float);
		}
	}
	glBindVertexArray(0);
}
void Renderer::close() {
	for(Buffer* b : {&model_, &cells_, &slice_, &marks_, &lines_}) { glDeleteVertexArrays(1, &b->vao); glDeleteBuffers(1, &b->vbo); }
	glDeleteProgram(program_);
}
void Renderer::fill(Buffer& b, const vector<float>& data) {
	glBindBuffer(GL_ARRAY_BUFFER, b.vbo);
	glBufferData(GL_ARRAY_BUFFER, (GLsizeiptr)(data.size()*sizeof(float)), data.data(), GL_DYNAMIC_DRAW);
	b.count = (int)(data.size()/11);
}
static void push(vector<float>& d, Vec3 p, Vec3 n, Vec3 move, float usage, float light=1) {
	d.insert(d.end(), {p.x, p.y, p.z, n.x, n.y, n.z, move.x, move.y, move.z, usage, light});
}

void Renderer::set_model(const TriMesh& mesh, float mm) {
	result_ = nullptr;
	slice_axis_ = -1;
	cells_ready_ = lines_ready_ = false;
	base_ = make_display_mesh(mesh, 1500000);
	if(base_.empty()) for(size_t i=0; i+2<mesh.v.size(); i+=3) { // very detailed: draw as it is
		Vec3 n = cross(mesh.v[i+1]-mesh.v[i], mesh.v[i+2]-mesh.v[i]);
		const float l = length(n);
		n = l>0 ? (1/l)*n : Vec3{0, 0, 1};
		for(int k=0; k<3; k++) base_.insert(base_.end(), {mesh.v[i+k].x, mesh.v[i+k].y, mesh.v[i+k].z});
		for(int k=0; k<3; k++) base_.insert(base_.end(), {n.x, n.y, n.z});
	}
	for(size_t t=0; t<base_.size(); t+=18) for(int k=0; k<9; k++) base_[t+k] *= mm;
	rebuild_model();
}
void Renderer::rebuild_model() {
	const size_t nt = base_.size()/18;
	scratch_.assign(nt*33, 0);
	#pragma omp parallel for
	for(size_t t=0; t<nt; t++) for(int k=0; k<3; k++) {
		const float *p=&base_[18*t+3*k], *n=p+9;
		float* o = &scratch_[33*t+11*k];
		Vec3 m;
		float u = 0;
		if(result_) result_->at({p[0], p[1], p[2]}, m, u);
		for(int i=0; i<3; i++) { o[i]=p[i]; o[3+i]=n[i]; }
		o[6]=m.x; o[7]=m.y; o[8]=m.z; o[9]=u; o[10]=1;
	}
	fill(model_, scratch_);
}
void Renderer::set_result(const Result* r) {
	result_ = r;
	slice_axis_ = -1;
	cells_ready_ = lines_ready_ = false;
	rebuild_model();
}
void Renderer::rebuild_cells() {
	cells_ready_ = true;
	scratch_.clear();
	if(result_) {
		const Result& r = *result_;
		const int* n = r.n;
		const size_t step[3]={1, (size_t)n[0], (size_t)n[0]*n[1]};
		for(int k=0; k<n[2]; k++) for(int j=0; j<n[1]; j++) for(int i=0; i<n[0]; i++) {
			const size_t c = i+j*step[1]+k*step[2];
			if(!r.solid[c]) continue;
			const int at[3]={i, j, k};
			for(int a=0; a<3; a++) for(int side=0; side<2; side++) {
				const int o = at[a]+(side ? 1 : -1);
				if(o>=0&&o<n[a]&&r.solid[side ? c+step[a] : c-step[a]]) continue;
				Vec3 normal;
				(a==0 ? normal.x : a==1 ? normal.y : normal.z) = side ? 1.0f : -1.0f;
				static const int order[6][2]={{0,0},{1,0},{1,1},{0,0},{1,1},{0,1}};
				for(const auto& q : order) {
					int p[3]={i, j, k};
					p[a] += side; p[(a+1)%3] += q[0]; p[(a+2)%3] += q[1];
					const size_t id = r.index(p[0], p[1], p[2]);
					push(scratch_, r.shown(p[0], p[1], p[2]), r.frame.direction(normal), r.frame.direction(r.move[id]), r.usage[id], (i+j+k)&1 ? 0.88f : 1.0f);
				}
			}
		}
	}
	fill(cells_, scratch_);
}
void Renderer::set_lines(const GCode* g, Vec3 center, float scale, const Frame& frame) { if(g!=gcode_) outside_ = g ? lines_outside(*g) : std::vector<uint8_t>(); gcode_frame_=frame; gcode_=g; gcode_center_=center; gcode_scale_=scale; lines_ready_=false; }
void Renderer::rebuild_lines(float top, bool inside) { // what can be seen, and everything in the highest layers
	lines_ready_ = true;
	lines_top_ = top;
	lines_inside_ = inside;
	scratch_.clear();
	if(gcode_) {
		float highest = -1e30f;
		auto z = [&](const Bead& b) { return gcode_scale_*(b.a.z-gcode_center_.z); };
		for(const Bead& b : gcode_->beads) if(z(b)<=top) highest = std::max(highest, z(b));
		const float open = highest-2.5f*gcode_scale_*std::max(gcode_->layer, 0.05f);
		size_t count = 0;
		for(size_t i=0; i<gcode_->beads.size(); i++) {
			const Bead& b = gcode_->beads[i];
			if(z(b)>top||(!inside&&!outside_[i]&&z(b)<open)) continue;
			const Vec3 p=gcode_scale_*(b.a-gcode_center_), q=gcode_scale_*(b.b-gcode_center_), d=q-p;
			const float l = length(d);
			if(!(l>0)) continue;
			const Vec3 s={-d.y/l, d.x/l, 0}, up={0, 0, 0.5f*gcode_scale_*b.height}, w=(0.5f*gcode_scale_*b.width)*s;
			const Frame& f = gcode_frame_;
			const int parts = result_ ? std::clamp((int)std::ceil(l/(2*std::max({result_->cell.x, result_->cell.y, result_->cell.z}))), 1, 500) : 1; // the load changes along a line
			if((count+=parts)>1500000) break; // about 800 MB
			const Vec3 from=p, along=(1.0f/parts)*d;
			Vec3 m, k;
			float u=0, v=0;
			if(result_) result_->at(f(from), k, v);
			for(int part=0; part<parts; part++) {
				const Vec3 p=from+(float)part*along, q=p+along;
				m = k;
				u = v;
				if(result_) result_->at(f(q), k, v);
				auto put = [&](Vec3 p, Vec3 n, Vec3 m, float u, float light=1) { push(scratch_, f(p), f.direction(n), m, u, light); };
				for(int side=-1; side<=1; side+=2) { // two slopes look like a round line
					const Vec3 n=0.72f*Vec3{0, 0, 1}+(0.72f*side)*s, e=(float)side*w-0.6f*up;
					put(p+up, n, m, u); put(q+up, n, k, v); put(q+e, n, k, v, 0.72f);
					put(p+up, n, m, u); put(q+e, n, k, v, 0.72f); put(p+e, n, m, u, 0.72f);
				}
			}
		}
	}
	fill(lines_, scratch_);
}
void Renderer::rebuild_slice(int axis, float at) {
	slice_axis_ = axis;
	slice_at_ = at;
	scratch_.clear();
	if(result_&&axis>=0&&result_->frame.turned) { // the blocks stand at an angle: look up many small squares
		const Result& r = *result_;
		const int b=(axis+1)%3, c=(axis+2)%3;
		Vec3 lo={1e30f, 1e30f, 1e30f}, hi=-1.0f*lo;
		for(int i=0; i<8; i++) {
			const Vec3 p = r.shown(i&1 ? r.n[0] : 0, i&2 ? r.n[1] : 0, i&4 ? r.n[2] : 0);
			lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
			hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
		}
		const float L[3]={lo.x, lo.y, lo.z}, U[3]={hi.x, hi.y, hi.z};
		const float step = std::max(0.5f*std::min({r.cell.x, r.cell.y, r.cell.z}), std::max(U[b]-L[b], U[c]-L[c])/700);
		Vec3 normal;
		(axis==0 ? normal.x : axis==1 ? normal.y : normal.z) = 1;
		const int nu=(int)std::ceil((U[b]-L[b])/step), nv=(int)std::ceil((U[c]-L[c])/step);
		auto at_ = [&](float u, float w) { float p[3]; p[axis]=at; p[b]=L[b]+u*step; p[c]=L[c]+w*step; return Vec3{p[0], p[1], p[2]}; };
		for(int w=0; w<nv; w++) for(int u=0; u<nu; u++) {
			if(!r.inside(at_(u+0.5f, w+0.5f))) continue;
			static const int order[6][2]={{0,0},{1,0},{1,1},{0,0},{1,1},{0,1}};
			for(const auto& o : order) {
				const Vec3 p = at_(u+o[0], w+o[1]);
				Vec3 m;
				float x = 0;
				r.at(p, m, x);
				push(scratch_, p, normal, m, x);
			}
		}
	} else if(result_&&axis>=0) {
		const Result& r = *result_;
		const int *n=r.n, b=(axis+1)%3, c=(axis+2)%3;
		const float size[3]={r.cell.x, r.cell.y, r.cell.z};
		const int layer = (int)std::floor(at/size[axis]+0.5f*n[axis]);
		if(layer>=0&&layer<n[axis]) {
			Vec3 normal;
			(axis==0 ? normal.x : axis==1 ? normal.y : normal.z) = 1;
			for(int v=0; v<n[c]; v++) for(int u=0; u<n[b]; u++) {
				int q[3];
				q[axis]=layer; q[b]=u; q[c]=v;
				if(!r.solid[q[0]+(size_t)n[0]*(q[1]+(size_t)n[1]*q[2])]) continue;
				static const int order[6][2]={{0,0},{1,0},{1,1},{0,0},{1,1},{0,1}};
				for(const auto& o : order) {
					float p[3];
					p[axis]=at; p[b]=(u+o[0]-0.5f*n[b])*size[b]; p[c]=(v+o[1]-0.5f*n[c])*size[c];
					Vec3 m;
					float x = 0;
					r.at({p[0], p[1], p[2]}, m, x);
					push(scratch_, {p[0], p[1], p[2]}, normal, m, x);
				}
			}
		}
	}
	fill(slice_, scratch_);
}

void Renderer::draw(const Camera& c, const Look& look, const vector<Colored>& marks, int fw, int fh, float s) {
	const Viewport& v = c.view;
	glViewport((int)(v.x*s), fh-(int)((v.y+v.h)*s), (int)(v.w*s), (int)(v.h*s));
	(void)fw;
	glEnable(GL_DEPTH_TEST);
	glDisable(GL_CULL_FACE);
	glDisable(GL_BLEND);
	glUseProgram(program_);
	auto u = [&](const char* name) { return glGetUniformLocation(program_, name); };
	float m[16];
	c.matrix(m);
	Vec3 r, up, t;
	c.axes(r, up, t);
	glUniformMatrix4fv(u("view"), 1, GL_FALSE, m);
	glUniform3f(u("toward"), t.x, t.y, t.z);
	glUniform3f(u("right"), r.x, r.y, r.z);
	glUniform3f(u("up"), up.x, up.y, up.z);
	glUniform1f(u("exaggerate"), look.result ? look.exaggerate*look.scale : 0);
	const float k = look.scale/std::max(look.top, 1e-12f);
	glUniform2f(u("scale"), look.by_bending ? 0 : k, look.by_bending ? k : 0);
	if(look.result) glUniform4f(u("plain"), 0, 0, 0, 0);
	else glUniform4f(u("plain"), 0.62f, 0.68f, 0.76f, 1);
	const int a = look.result ? look.slice_axis : -1;
	glUniform4f(u("cut"), a==0, a==1, a==2, a>=0 ? look.slice : 1e30f);
	const Vec3 l = look.layer_direction;
	glUniform4f(u("layers"), l.x, l.y, l.z, look.layers ? 1/std::max(look.layer, 1e-3f) : 0);
	glUniform1f(u("layer_start"), look.layer_start);
	glUniform1i(u("cracks"), look.cracks&&look.result);
	glUniform1i(u("flat_light"), 0);
	glUniform4f(u("circle"), 0, 0, 0, 0);
	auto show = [](const Buffer& b) { if(b.count) { glBindVertexArray(b.vao); glDrawArrays(GL_TRIANGLES, 0, b.count); } };
	if(look.lines&&gcode_) { if(!lines_ready_||lines_top_!=look.lines_top||lines_inside_!=(a>=0)) rebuild_lines(look.lines_top, a>=0); glUniform4f(u("layers"), 0, 0, 0, 0); show(lines_); }
	else if(look.cells&&look.result) { if(!cells_ready_) rebuild_cells(); show(cells_); }
	else show(model_);
	if(a>=0&&!(look.lines&&gcode_)) {
		if(slice_axis_!=a||slice_at_!=look.slice) rebuild_slice(a, look.slice);
		glUniform4f(u("cut"), 0, 0, 0, 1);
		glUniform1i(u("flat_light"), 1);
		show(slice_);
		glUniform1i(u("flat_light"), 0);
		glUniform4f(u("cut"), a==0, a==1, a==2, look.slice);
	}
	glUniform4f(u("layers"), 0, 0, 0, 0);
	glEnable(GL_BLEND);
	glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
	glEnable(GL_POLYGON_OFFSET_FILL);
	glPolygonOffset(-2, -4);
	for(const Colored& mark : marks) {
		scratch_.clear();
		for(const PatchTriangle& q : mark.triangles) for(const Vec3& p : q.p) {
			Vec3 move;
			float x = 0;
			if(result_&&look.result&&look.exaggerate!=0) result_->at(p, move, x);
			push(scratch_, p, q.n, move, 0);
		}
		fill(marks_, scratch_);
		glUniform4f(u("plain"), mark.r, mark.g, mark.b, 0.85f);
		glUniform4f(u("circle"), mark.center.x, mark.center.y, mark.center.z, mark.radius);
		show(marks_);
	}
	glDisable(GL_POLYGON_OFFSET_FILL);
	glBindVertexArray(0);
	glUseProgram(0);
	glDisable(GL_DEPTH_TEST);
}
