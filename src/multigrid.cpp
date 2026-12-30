#include "multigrid.hpp"
#include "linear.hpp"
#include <CL/opencl.hpp>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numeric>
#include <omp.h>
#include <stdexcept>
using std::vector;

// The compiler makes a second version of these for processors that calculate with 8 numbers at once: about 9 times as fast
#if defined(__x86_64__)&&defined(__GNUC__)&&__GNUC__>=12&&!defined(__clang__)
#define FAST __attribute__((target_clones("arch=x86-64-v3", "default"), optimize("O3")))
#else
#define FAST
#endif
typedef float Vf __attribute__((vector_size(32), aligned(4)));
typedef double Vd __attribute__((vector_size(32), aligned(8)));
template<class N> struct Number { typedef N T; }; // what one of its parts is
template<class T> struct Pack;
template<> struct Pack<float> { typedef Vf V; };
template<> struct Pack<double> { typedef Vd V; };

// ---- cells with their own matrix. Not the 24 movements of the corners matter, but the 18 ways to deform: 6 stretches and 12 bendings. Moving and turning the
// cell as a whole drops out exactly, so that 171 rounded numbers are enough, even for the 64 bit solver: that changes the stiffness by 0.00001 %, never its nature
template<class N> static inline __attribute__((always_inline)) void to_modes(const N u[24], const double per[3], N w[18]) { // per: 1/size of the cell
	N c[8][3];
	for(int a=0; a<8; a++) for(int g=0; g<3; g++) c[a][g] = u[3*a+g];
	for(int bit=1; bit<8; bit*=2) for(int a=0; a<8; a++) if(!(a&bit)) for(int g=0; g<3; g++) { const N lo=c[a][g], hi=c[a|bit][g]; c[a][g] = lo+hi; c[a|bit][g] = hi-lo; }
	typedef typename Number<N>::T T;
	const T x=(T)per[0], y=(T)per[1], z=(T)per[2];
	w[0] = x*c[1][0]; w[1] = y*c[2][1]; w[2] = z*c[4][2];
	w[3] = y*c[2][0]+x*c[1][1]; w[4] = z*c[4][1]+y*c[2][2]; w[5] = z*c[4][0]+x*c[1][2];
	for(int g=0; g<3; g++) { w[6+g] = c[3][g]; w[9+g] = c[5][g]; w[12+g] = c[6][g]; w[15+g] = c[7][g]; }
}
template<class N> static inline __attribute__((always_inline)) void from_modes(const N w[18], const double per[3], N u[24]) { // the transpose
	typedef typename Number<N>::T T;
	const T x=(T)per[0], y=(T)per[1], z=(T)per[2];
	N c[8][3];
	for(int g=0; g<3; g++) { c[0][g] = N{}; c[3][g] = w[6+g]; c[5][g] = w[9+g]; c[6][g] = w[12+g]; c[7][g] = w[15+g]; }
	c[1][0] = x*w[0]; c[2][0] = y*w[3]; c[4][0] = z*w[5];
	c[1][1] = x*w[3]; c[2][1] = y*w[1]; c[4][1] = z*w[4];
	c[1][2] = x*w[5]; c[2][2] = y*w[4]; c[4][2] = z*w[2];
	for(int bit=1; bit<8; bit*=2) for(int a=0; a<8; a++) if(!(a&bit)) for(int g=0; g<3; g++) { const N lo=c[a][g], hi=c[a|bit][g]; c[a][g] = lo-hi; c[a|bit][g] = lo+hi; }
	for(int a=0; a<8; a++) for(int g=0; g<3; g++) u[3*a+g] = c[a][g];
}
static const int OWN = 171; // upper half of 18 x 18, by rows
template<class N> static inline __attribute__((always_inline)) void own_product(const float* K, const N w[18], N s[18]) {
	typedef typename Number<N>::T T;
	for(int i=0; i<18; i++) s[i] = N{};
	for(int i=0; i<18; i++) {
		N t = (T)K[0]*w[i];
		for(int j=1; j<18-i; j++) { t += (T)K[j]*w[i+j]; s[i+j] += (T)K[j]*w[i]; }
		s[i] += t;
		K += 18-i;
	}
}

static const uint16_t OWN_TYPE = 65535;
struct Grid { // the finest level: only cells and nodes that exist. Anchored nodes are there too, but never move
	int n[3];
	int nodes=0, cells=0;
	vector<int32_t> id;       // per grid node -> node, -1: none. Only while preparing
	vector<int32_t> place;    // per node: grid node (up to 2 billion)
	vector<int32_t> moving;   // per free node -> node
	vector<int32_t> fixed;    // anchored nodes
	vector<int32_t> sprung;   // nodes that are held by springs ...
	vector<double> springs;   // ... and those, 6 numbers each like Blocks::Spring
	vector<int32_t> cell_at;  // per cell: grid cell
	vector<std::array<int32_t, 4>> edge; // per cell: the first node of its 4 edges along x. The second one always follows
	vector<uint16_t> type;    // per cell: which element matrix, or OWN_TYPE
	vector<float> own;        // OWN numbers for every cell of that type, in the same order
	vector<int32_t> row_own;  // per line: the first of them
	vector<float> own_weight; // see weight
	double per[3] = {1, 1, 1}; // 1/size of a cell
	vector<float> fill;       // per cell
	vector<int32_t> row;      // where every line of cells along x starts
	vector<int32_t> color[4]; // lines that share no nodes
	vector<double> K;         // 24 x 24 per type
	vector<float> Kf;
	vector<double> weight;    // per type: how much larger than its own 3 x 3 blocks the matrix can be. The sum over all cells with these weights is an upper limit everywhere, no matter how full the cells are
	vector<float> D;          // per node: inverse of its own 3 x 3 block, xx yy zz xy yz xz
};

template<class T> static inline __attribute__((always_inline)) void cell_product(const T* K, const T* const x[4], T* y) { // y = K x, 24 numbers
	typedef typename Pack<T>::V V;
	const int W=32/sizeof(T), R=24/W;
	V a[R]={}, b[R]={};
	for(int e=0; e<4; e++) for(int g=0; g<6; g+=2) {
		const T* k = K+24*(6*e+g);
		const T p=x[e][g], q=x[e][g+1];
		for(int r=0; r<R; r++) { a[r] += p**(const V*)(k+r*W); b[r] += q**(const V*)(k+24+r*W); }
	}
	for(int r=0; r<R; r++) *(V*)(y+r*W) = a[r]+b[r];
}
FAST static void line_product(const Grid& g, const double* K, int from, int to, int own, const double* x, double* y) {
	for(int c=from; c<to; c++) {
		double t[24];
		const auto& e = g.edge[c];
		const double* const in[4] = {x+3*(size_t)e[0], x+3*(size_t)e[1], x+3*(size_t)e[2], x+3*(size_t)e[3]};
		if(g.type[c]==OWN_TYPE) {
			double u[24], w[18], s[18];
			for(int a=0; a<4; a++) for(int i=0; i<6; i++) u[6*a+i] = in[a][i];
			to_modes(u, g.per, w);
			own_product(&g.own[OWN*(size_t)own++], w, s);
			from_modes(s, g.per, t);
		} else cell_product<double>(K+576*g.type[c], in, t);
		const double f = g.fill[c];
		for(int a=0; a<4; a++) { double* o = y+3*(size_t)e[a]; for(int i=0; i<6; i++) o[i] += f*t[6*a+i]; }
	}
}
FAST static void line_product(const Grid& g, const float* K, int from, int to, int own, const float* x, float* y) {
	for(int c=from; c<to; c++) {
		float t[24];
		const auto& e = g.edge[c];
		const float* const in[4] = {x+3*(size_t)e[0], x+3*(size_t)e[1], x+3*(size_t)e[2], x+3*(size_t)e[3]};
		if(g.type[c]==OWN_TYPE) {
			float u[24], w[18], s[18];
			for(int a=0; a<4; a++) for(int i=0; i<6; i++) u[6*a+i] = in[a][i];
			to_modes(u, g.per, w);
			own_product(&g.own[OWN*(size_t)own++], w, s);
			from_modes(s, g.per, t);
		} else cell_product<float>(K+576*g.type[c], in, t);
		const float f = g.fill[c];
		for(int a=0; a<4; a++) { float* o = y+3*(size_t)e[a]; for(int i=0; i<6; i++) o[i] += f*t[6*a+i]; }
	}
}
template<class T> static void multiply(const Grid& g, const vector<T>& K, const T* x, T* y) { // y = A x
	#pragma omp parallel
	{
		#pragma omp for schedule(static)
		for(int i=0; i<g.nodes; i++) y[3*(size_t)i] = y[3*(size_t)i+1] = y[3*(size_t)i+2] = 0;
		for(int c=0; c<4; c++) {
			#pragma omp for schedule(dynamic, 16)
			for(size_t l=0; l<g.color[c].size(); l++) line_product(g, K.data(), g.row[g.color[c][l]], g.row[g.color[c][l]+1], g.row_own[g.color[c][l]], x, y);
		}
	}
	for(size_t i=0; i<g.sprung.size(); i++) {
		const double* const k = &g.springs[6*i];
		const T* const u = x+3*(size_t)g.sprung[i];
		T* const o = y+3*(size_t)g.sprung[i];
		o[0] += (T)(k[0]*u[0]+k[3]*u[1]+k[5]*u[2]); o[1] += (T)(k[3]*u[0]+k[1]*u[1]+k[4]*u[2]); o[2] += (T)(k[5]*u[0]+k[4]*u[1]+k[2]*u[2]);
	}
	for(const int q : g.fixed) y[3*(size_t)q] = y[3*(size_t)q+1] = y[3*(size_t)q+2] = 0;
}

// ---- coarser levels: 6 x 6 blocks
struct Level {
	int n = 0; // bodies
	vector<std::array<int32_t, 3>> box; // where it is
	vector<std::array<double, 3>> middle; // mm
	double size = 1;      // rotations are multiplied by this, so that they count as movements
	vector<int32_t> ptr, col;
	vector<double> exact; // 36 per block, by columns. 64 bit while preparing: rounded values make long thin parts too stiff on the next levels
	vector<float> val;    // the same, for the work
	vector<float> D;      // inverse of the diagonal blocks
	double top = 1;       // largest eigenvalue of D A
	// to the next level
	vector<int32_t> body; // per node of this level: of the next one, -1: none
	vector<std::array<float, 3>> arm; // from the middle of that body, times 1/size of the next level
	float turn = 1;       // rotation of the body -> rotation here
	// the last level is solved exactly
	vector<double> factor;
	vector<float> x, r, d, t;
};
FAST static void row_product(const Level& l, int i, const float* x, float* y) {
	float s[6]={};
	for(int k=l.ptr[i]; k<l.ptr[i+1]; k++) {
		const float *v=&l.val[36*(size_t)k], *u=x+6*(size_t)l.col[k];
		for(int g=0; g<6; g++) for(int r=0; r<6; r++) s[r] += v[6*g+r]*u[g];
	}
	for(int r=0; r<6; r++) y[r] = s[r];
}
static void multiply(const Level& l, const float* x, float* y) {
	#pragma omp parallel for schedule(static, 64) if(l.n>800)
	for(int i=0; i<l.n; i++) row_product(l, i, x, y+6*(size_t)i);
}

template<int N> static bool invert(double* a) { // symmetric, positive. Directions without stiffness are left out
	double d[N], inv[N][N]={};
	double L[N][N]={};
	for(int i=0; i<N; i++) d[i] = a[i*N+i];
	bool dead[N]={};
	for(int j=0; j<N; j++) {
		double p = a[j*N+j];
		for(int k=0; k<j; k++) p -= L[j][k]*L[j][k];
		if(!(p>1e-6*d[j])||!(d[j]>0)) { dead[j] = true; continue; }
		L[j][j] = std::sqrt(p);
		for(int i=j+1; i<N; i++) { double s = a[i*N+j]; for(int k=0; k<j; k++) s -= L[i][k]*L[j][k]; L[i][j] = s/L[j][j]; }
	}
	for(int c=0; c<N; c++) {
		if(dead[c]) continue;
		double y[N]={};
		for(int i=0; i<N; i++) { if(dead[i]) continue; double s = i==c; for(int k=0; k<i; k++) s -= L[i][k]*y[k]; y[i] = s/L[i][i]; }
		for(int i=N-1; i>=0; i--) { if(dead[i]) { y[i] = 0; continue; } double s = y[i]; for(int k=i+1; k<N; k++) s -= L[k][i]*y[k]; y[i] = s/L[i][i]; }
		for(int i=0; i<N; i++) inv[i][c] = y[i];
	}
	memcpy(a, inv, sizeof(inv));
	return true;
}
static inline void times_D(const float* D, const float* r, float* z) {
	const float a=r[0], b=r[1], c=r[2];
	z[0] = D[0]*a+D[3]*b+D[5]*c;
	z[1] = D[3]*a+D[1]*b+D[4]*c;
	z[2] = D[5]*a+D[4]*b+D[2]*c;
}
static inline void times_D6(const float* D, const float* r, float* z) { for(int i=0; i<6; i++) { float s = 0; for(int j=0; j<6; j++) s += D[6*j+i]*r[j]; z[i] = s; } }

// ---- the first coarse level is calculated body by body, with the few cells around it
typedef double Real;
typedef Real V4 __attribute__((vector_size(32), aligned(8))); // may stand anywhere in memory
struct Six { V4 a, b; }; // one row for the 6 movements of a body (and 2 unused)
template<> struct Number<Six> { typedef Real T; };
#define SMALL static inline __attribute__((always_inline))
SMALL Six operator+(const Six& p, const Six& q) { return {p.a+q.a, p.b+q.b}; }
SMALL Six operator-(const Six& p, const Six& q) { return {p.a-q.a, p.b-q.b}; }
SMALL Six operator*(Real f, const Six& q) { return {f*q.a, f*q.b}; }
SMALL void operator+=(Six& p, const Six& q) { p.a += q.a; p.b += q.b; }
FAST static void own_product6(const float* K, const double per[3], double f, const Six* const x[8], Six* const y[8]) {
	Six u[24], w[18], s[18];
	for(int i=0; i<24; i++) u[i] = x[i/3][i%3];
	to_modes(u, per, w);
	own_product(K, w, s);
	from_modes(s, per, u);
	for(int i=0; i<24; i++) y[i/3][i%3] += f*u[i];
}
FAST static void cell_product6(const double* K, double f, const Six* const x[8], Six* const y[8]) {
	// four rows together: the processor can calculate the next sum before the last one is finished
	for(int i=0; i<24; i+=4) {
		V4 s[8] = {};
		const double* k = K+24*i; // symmetric
		for(int j=0; j<24; j++) {
			const Six& u = x[j/3][j%3];
			const V4 p=u.a, q=u.b;
			for(int r=0; r<4; r++) { s[2*r] += k[24*r+j]*p; s[2*r+1] += k[24*r+j]*q; }
		}
		for(int r=0; r<4; r++) { Six& o = y[(i+r)/3][(i+r)%3]; o.a += f*s[2*r]; o.b += f*s[2*r+1]; }
	}
}
FAST static void outer6(const Six* s, const Six* v, int rows, double out[6][8]) { // out += s' v
	for(int i=0; i<rows; i++) {
		const double* p = (const double*)&s[i];
		for(int a=0; a<6; a++) { V4* o = (V4*)out[a]; o[0] += p[a]*v[i].a; o[1] += p[a]*v[i].b; }
	}
}

// ---- the same on the graphics card: the grid and the first coarse level. The small rest stays on the processor
static std::string kernels() { // written out by the program, because the compiler of the card doesn't unroll loops well
	std::string s = R"(
#pragma OPENCL EXTENSION cl_khr_fp64 : enable
kernel void start(global float* x, global const double* b, global float* r, int n, float scale) { // x = 0, r = b
	const int i = get_global_id(0);
	if(i<n) { x[i] = 0; r[i] = (float)(b[i]*scale); }
}
kernel void divide(global const float* D, global const float* r, global float* d, global float* x, int n, float a, float b) { // d = a d + b D r, x += d
	const int i = get_global_id(0);
	if(i>=n) return;
	const float3 v = vload3(i+1, r);
	float3 o = b*(float3)(D[i]*v.x+D[i+3*n]*v.y+D[i+5*n]*v.z, D[i+3*n]*v.x+D[i+n]*v.y+D[i+4*n]*v.z, D[i+5*n]*v.x+D[i+4*n]*v.y+D[i+2*n]*v.z);
	if(a!=0) o += a*vload3(i+1, d);
	vstore3(o, i+1, d);
	vstore3(vload3(i+1, x)+o, i+1, x);
}
kernel void only_divide(global const float* D, global const float* r, global float* d, int n, float a, float b) {
	const int i = get_global_id(0);
	if(i>=n) return;
	const float3 v = vload3(i+1, r);
	float3 o = b*(float3)(D[i]*v.x+D[i+3*n]*v.y+D[i+5*n]*v.z, D[i+3*n]*v.x+D[i+n]*v.y+D[i+4*n]*v.z, D[i+5*n]*v.x+D[i+4*n]*v.y+D[i+2*n]*v.z);
	if(a!=0) o += a*vload3(i+1, d);
	vstore3(o, i+1, d);
}
#define ARM(code, b) (vload3(b, corner)+(float3)((code)%3, (code)/3%3, (code)/9)*(float3)(hx, hy, hz))
kernel void gather(global const int* first, global const uint* list, global const float* corner, global const float* r, global const float* t, global float* o, int n, float relax, float hx, float hy, float hz) { // forces on the nodes -> on the bodies
	const int i = get_global_id(0);
	if(i>=n) return;
	float3 f=0, m=0;
	const int end = first[i+1];
	for(int k=first[i]; k<end; k++) {
		const uint q=list[k]&134217727u, c=list[k]>>27;
		const float3 v = vload3(q+1, r)-relax*vload3(q+1, t);
		f += v;
		m += cross(ARM(c, i), v);
	}
	vstore3(f, 2*i, o);
	vstore3(m, 2*i+1, o);
}
kernel void spread(global const uint* body, global const float* corner, global const float* u, global float* d, int n, float hx, float hy, float hz) { // movement of the bodies -> of the nodes
	const int i = get_global_id(0);
	if(i>=n) return;
	float3 o = 0;
	if(body[i]!=~0u) {
		const uint b=body[i]&134217727u, c=body[i]>>27;
		o = vload3(2*b, u)+cross(vload3(2*b+1, u), ARM(c, b));
	}
	vstore3(o, i+1, d);
}
kernel void body_product(global const int* slice, global const int* col, global const float* val, global const float* x, global float* y, int n, int skip, float alpha, float beta) {
	const int i=get_global_id(0), s=i/32, l=i%32;
	if(i>=n) return;
	float a=0, b=0, c=0, d=0, e=0, f=0;
	for(int k=slice[s]; k<slice[s+1]; k++) {
		const int q = col[32*k+l];
		if(q<0) break;
		global const float* v = val+(size_t)1152*(k-skip)+l;
		const float3 u=vload3(2*q, x), w=vload3(2*q+1, x);
		#define SUM(o, r) o += v[32*r]*u.x+v[32*(r+6)]*u.y+v[32*(r+12)]*u.z+v[32*(r+18)]*w.x+v[32*(r+24)]*w.y+v[32*(r+30)]*w.z;
		SUM(a, 0) SUM(b, 1) SUM(c, 2) SUM(d, 3) SUM(e, 4) SUM(f, 5)
	}
	float3 p=beta*(float3)(a, b, c), q=beta*(float3)(d, e, f);
	if(alpha!=0) { p += alpha*vload3(2*i, y); q += alpha*vload3(2*i+1, y); }
	vstore3(p, 2*i, y);
	vstore3(q, 2*i+1, y);
}
kernel void body_divide(global const float* D, global const float* r, global float* d, global float* x, int n, float a, float b, int add) {
	const int i = get_global_id(0);
	if(i>=n) return;
	float o[6] = {0, 0, 0, 0, 0, 0};
	for(int c=0; c<6; c++) { const float v = b*r[6*i+c]; for(int k=0; k<6; k++) o[k] += D[(6*c+k)*n+i]*v; }
	for(int k=0; k<6; k++) {
		if(a!=0) o[k] += a*d[6*i+k];
		d[6*i+k] = o[k];
		if(add) x[6*i+k] = (add==2 ? 0 : x[6*i+k])+o[k];
	}
}
kernel void hold(global double* y, global const int* fixed, int n) { const int i = get_global_id(0); if(i<n) vstore3((double3)(0), fixed[i], y); } // anchored nodes
kernel void add(global float* x, global const float* d, int n) { const int i = get_global_id(0); if(i<n) x[i] += d[i]; }
kernel void direction(global double* p, global const float* x, int n, double a, double b) { const int i = get_global_id(0); if(i<n) p[i] = a*x[i]+(b!=0 ? b*p[i] : 0); }
#define TOTAL(value) const int i=get_global_id(0), all=get_global_size(0), l=get_local_id(0); double s = 0; for(int k=i; k<n; k+=all) s += value; \
	mine[l] = s; barrier(CLK_LOCAL_MEM_FENCE); if(l==0) { s = 0; for(int k=0; k<(int)get_local_size(0); k++) s += mine[k]; sums[get_group_id(0)] = s; }
kernel void dot_dd(global const double* a, global const double* b, int n, global double* sums, local double* mine) { TOTAL(a[k]*b[k]) }
kernel void dot_df(global const double* a, global const float* b, int n, global double* sums, local double* mine) { TOTAL(a[k]*b[k]) }
kernel void forward(global double* u, global double* b, global const double* p, global const double* q, int n, double a, global double* sums, local double* mine) { // u += a p, b -= a q, b b
	TOTAL((u[k] += a*p[k], b[k] -= a*q[k], b[k]*b[k]))
}
)";
	static const int x[8]={0,1,0,1,0,1,0,1}, y[8]={0,0,1,1,0,0,1,1}, z[8]={0,0,0,0,1,1,1,1};
	auto num = [](int i) { return std::to_string(i); };
	for(const std::string T : {"float", "double"}) s += "kernel void spring_"+T+"(global const "+T+"* x, global "+T+"* y, global const int* at, global const double* k, int n, float beta) {\n"
		"const int i=get_global_id(0); if(i>=n) return; const int q = at[i]+1; const "+T+"3 u = vload3(q, x); global const double* m = k+6*i;\n"
		"vstore3(vload3(q, y)+beta*("+T+"3)(m[0]*u.x+m[3]*u.y+m[5]*u.z, m[3]*u.x+m[1]*u.y+m[4]*u.z, m[5]*u.x+m[4]*u.y+m[2]*u.z), q, y); }\n";
	for(const std::string T : {"float", "double"}) {
		s += "kernel void product_"+T+"(global const "+T+"* x, global "+T+"* y, global const int* near, global const int* cells, global const ushort* flags, global const float* fill, global const ushort* type, constant "+T+"* W, global const "+T+"* K, int n, float alpha, float beta) {\n"
			"const int i = get_global_id(0); if(i>=n) return; const uint m = flags[i]; if(m&256) { vstore3(("+T+"3)(0), i+1, y); return; }\n";
		for(int l=0, k=0; l<9; l++) {
			s += "const int l"+num(l)+" = "+(l==4 ? "i+1" : "near[i+n*"+num(k++)+"]")+";\n";
			for(int a=0; a<3; a++) s += "const "+T+"3 u"+num(3*l+a)+" = vload3(l"+num(l)+(a==0 ? "-1" : a==2 ? "+1" : "")+", x);\n";
		}
		s += T+"3 s = 0;\n";
		for(int t=0; t<8; t++) { // the cell in which this node is corner t
			s += "if(m&"+num(1<<t)+") { const int c = cells[i+n*"+num((1-y[t])+2*(1-z[t]))+"]"+(x[t] ? "-1" : "")+"; const int k = type[c]; const "+T+" f = fill[c];\n";
			for(int kind=0; kind<2; kind++) {
				s += kind ? "else { global const "+T+"* M = K+576*k;\n" : "if(k==0) {\n";
				s += "s += f*("+T+"3)(";
				for(int r=0; r<3; r++) for(int c=0; c<8; c++) {
					const std::string u = "u"+num((x[c]-x[t]+1)+3*(y[c]-y[t]+1)+9*(z[c]-z[t]+1));
					for(int g=0; g<3; g++) s += (c+g ? "+" : r ? "," : "")+std::string(kind ? "M[" : "W[")+num(24*(3*t+r)+3*c+g)+"]*"+u+"."+"xyz"[g];
				}
				s += "); }\n";
			}
			s += "}\n";
		}
		s += "s *= beta; if(alpha!=0) s += alpha*vload3(i+1, y); vstore3(s, i+1, y); }\n";
	}
	// cells with their own matrix, eight times: cells that are calculated at the same time share no nodes
	for(const std::string T : {"float", "double"}) {
		s += "kernel void own_"+T+"(global const "+T+"* x, global "+T+"* y, global const int* edge, global const float* fill, global const float* K, int from, int n, float beta, float hx, float hy, float hz) {\n"
			"const int i=get_global_id(0), e=from+i; if(i>=n) return; const "+T+" f = beta*fill[e]; if(f==0) return; global const float* v = K+(size_t)"+num(32*OWN)+"*(e/32)+e%32;\n";
		for(int a=0; a<8; a++) s += T+"3 c"+num(a)+" = vload3(edge["+num(a/2)+"+4*e]"+(a%2 ? "+1" : "")+", x);\n";
		s += T+"3 t;\n";
		for(int bit=1; bit<8; bit*=2) for(int a=0; a<8; a++) if(!(a&bit)) s += "t = c"+num(a)+"; c"+num(a)+" = t+c"+num(a|bit)+"; c"+num(a|bit)+" -= t;\n";
		static const char* const mode[18] = {"hx*c1.x", "hy*c2.y", "hz*c4.z", "hy*c2.x+hx*c1.y", "hz*c4.y+hy*c2.z", "hz*c4.x+hx*c1.z", "c3.x", "c3.y", "c3.z", "c5.x", "c5.y", "c5.z", "c6.x", "c6.y", "c6.z", "c7.x", "c7.y", "c7.z"};
		for(int m=0; m<18; m++) s += "const "+T+" w"+num(m)+" = f*("+mode[m]+"); "+T+" s"+num(m)+" = 0;\n";
		s += T+" k;\n";
		for(int a=0, k=0; a<18; a++) for(int b=a; b<18; b++, k++) s += "k = v["+num(32*k)+"]; s"+num(a)+" += k*w"+num(b)+";"+(a!=b ? " s"+num(b)+" += k*w"+num(a)+";" : "")+"\n";
		const std::string v = "("+T+"3)(";
		s += "c0 = 0; c1 = "+v+"hx*s0, hx*s3, hx*s5); c2 = "+v+"hy*s3, hy*s1, hy*s4); c4 = "+v+"hz*s5, hz*s4, hz*s2); c3 = "+v+"s6, s7, s8); c5 = "+v+"s9, s10, s11); c6 = "+v+"s12, s13, s14); c7 = "+v+"s15, s16, s17);\n";
		for(int bit=1; bit<8; bit*=2) for(int a=0; a<8; a++) if(!(a&bit)) s += "t = c"+num(a)+"; c"+num(a)+" = t-c"+num(a|bit)+"; c"+num(a|bit)+" += t;\n";
		for(int a=0; a<8; a++) { const std::string at = "edge["+num(a/2)+"+4*e]"+(a%2 ? "+1" : ""); s += "vstore3(vload3("+at+", y)+c"+num(a)+", "+at+", y);\n"; }
		s += "}\n";
	}
	return s;
}
struct Card { // the graphics card itself. Shared by all, because building the program takes a while
	cl::Context context;
	cl::Device device;
	cl::Program program;
	std::string name;
	size_t memory = 0;
	static std::shared_ptr<Card>& last() { static std::shared_ptr<Card> card; return card; }
	static std::shared_ptr<Card> find() {
		if(last()) return last();
		vector<cl::Platform> platforms;
		cl::Platform::get(&platforms);
		for(const auto& p : platforms) {
			vector<cl::Device> devices;
			try { p.getDevices(CL_DEVICE_TYPE_GPU, &devices); } catch(const cl::Error&) { continue; }
			for(const auto& d : devices) {
				if(d.getInfo<CL_DEVICE_HOST_UNIFIED_MEMORY>()) continue; // the slow one inside of the processor
				if(d.getInfo<CL_DEVICE_EXTENSIONS>().find("cl_khr_fp64")==std::string::npos) continue;
				auto c = std::make_shared<Card>();
				c->device = d;
				c->context = cl::Context(d);
				c->name = d.getInfo<CL_DEVICE_NAME>().c_str();
				c->memory = d.getInfo<CL_DEVICE_GLOBAL_MEM_SIZE>();
				c->program = cl::Program(c->context, kernels());
				try { c->program.build({d}, "-cl-mad-enable -cl-no-signed-zeros"); }
				catch(const cl::Error&) { throw std::runtime_error("the program for the card can't be built: "+c->program.getBuildInfo<CL_PROGRAM_BUILD_LOG>(d).substr(0, 500)); }
				return last() = c;
			}
		}
		return nullptr;
	}
};
struct Multigrid::Gpu {
	std::shared_ptr<Card> card;
	cl::CommandQueue queue;
	int n=0, bodies=0, groups=0;
	size_t bytes = 0;
	cl::Buffer near, cells, flags, fill, type, whole, whole_f, K, Kf, D;
	cl::Buffer first, list, corner, body;
	cl::Buffer slice, col, bD;
	struct Piece { cl::Buffer val; int from, to, skip; }; // one buffer can only be a quarter of the memory
	vector<Piece> pieces;
	struct Own { cl::Buffer edge, fill, val; int n; vector<std::array<int, 2>> colors; vector<int32_t> cell; }; // cells with their own matrix; where each color starts and how many it has
	vector<Own> own;
	cl::Buffer fixed, sprung, springs;
	int anchored=0, held=0; // how many nodes are fixed, and on springs
	vector<int32_t> place; // of every body on the card: those with about as many neighbors are side by side
	cl::Buffer u, b, p, q, x, r, d, t, bx, br, bd, bt, sums;
	cl::Kernel start, divide, only_divide, gather, spread, body_product, body_divide, add, direction, dot_dd, dot_df, forward, product_f, product_d, own_f, own_d, hold, spring_f, spring_d;
	vector<float> move; // between the card and the processor
	vector<double> parts;
	float hx, hy, hz, px, py, pz;

	explicit Gpu(std::shared_ptr<Card> c) : card(std::move(c)), queue(card->context, card->device) {
		const cl::Program& p = card->program;
		start = cl::Kernel(p, "start"); divide = cl::Kernel(p, "divide"); only_divide = cl::Kernel(p, "only_divide"); gather = cl::Kernel(p, "gather"); spread = cl::Kernel(p, "spread");
		body_product = cl::Kernel(p, "body_product"); body_divide = cl::Kernel(p, "body_divide"); add = cl::Kernel(p, "add"); direction = cl::Kernel(p, "direction");
		dot_dd = cl::Kernel(p, "dot_dd"); dot_df = cl::Kernel(p, "dot_df"); forward = cl::Kernel(p, "forward"); product_f = cl::Kernel(p, "product_float"); product_d = cl::Kernel(p, "product_double"); own_f = cl::Kernel(p, "own_float"); own_d = cl::Kernel(p, "own_double"); hold = cl::Kernel(p, "hold"); spring_f = cl::Kernel(p, "spring_float"); spring_d = cl::Kernel(p, "spring_double");
	}
	static size_t size_of(const cl::Buffer& b) { return b() ? b.getInfo<CL_MEM_SIZE>() : 0; }
	cl::Buffer empty(size_t size) {
		size = std::max<size_t>(size, 8);
		if((double)(bytes+size)>0.97*card->memory) throw std::runtime_error("too large for its memory");
		bytes += size;
		return cl::Buffer(card->context, CL_MEM_READ_WRITE, size);
	}
	template<class V> void send(cl::Buffer& to, const V& v) {
		const size_t size = v.size()*sizeof(v[0]);
		if(size_of(to)!=std::max<size_t>(size, 8)) { bytes -= size_of(to); to = cl::Buffer(); to = empty(size); }
		if(size) queue.enqueueWriteBuffer(to, CL_TRUE, 0, size, v.data());
	}
	template<class... A> void run(cl::Kernel& k, size_t items, const A&... args) {
		int i = 0;
		(k.setArg(i++, args), ...);
		queue.enqueueNDRangeKernel(k, cl::NullRange, cl::NDRange((items+63)/64*64), cl::NDRange(64));
	}
	template<class... A> double total(cl::Kernel& k, const A&... args) {
		int i = 0;
		(k.setArg(i++, args), ...);
		k.setArg(i++, sums);
		k.setArg(i++, cl::Local(128*sizeof(double)));
		queue.enqueueNDRangeKernel(k, cl::NullRange, cl::NDRange(128*128), cl::NDRange(128));
		parts.resize(128);
		queue.enqueueReadBuffer(sums, CL_TRUE, 0, 128*sizeof(double), parts.data());
		return std::accumulate(parts.begin(), parts.end(), 0.0);
	}
	void product(const cl::Buffer& x, const cl::Buffer& y, bool exact, float alpha, float beta) { // y = alpha y + beta A x
		run(exact ? product_d : product_f, n, x, y, near, cells, flags, fill, type, exact ? whole : whole_f, exact ? K : Kf, n, alpha, beta);
		if(held) run(exact ? spring_d : spring_f, held, x, y, sprung, springs, held, beta);
		if(own.empty()) return;
		for(const Own& o : own) for(const auto& c : o.colors) if(c[1]) run(exact ? own_d : own_f, c[1], x, y, o.edge, o.fill, o.val, c[0], c[1], beta, px, py, pz);
		if(exact&&anchored) run(hold, anchored, y, fixed, anchored); // elsewhere nobody looks at them
	}
	void product_bodies(const cl::Buffer& x, const cl::Buffer& y, float alpha, float beta) {
		for(const Piece& k : pieces) {
			int i = 0;
			for(const cl::Buffer* a : {(const cl::Buffer*)&slice, (const cl::Buffer*)&col, &k.val, &x, &y}) body_product.setArg(i++, *a);
			body_product.setArg(i++, bodies); body_product.setArg(i++, k.skip); body_product.setArg(i++, alpha); body_product.setArg(i++, beta);
			queue.enqueueNDRangeKernel(body_product, cl::NDRange(32*k.from), cl::NDRange(32*(k.to-k.from)), cl::NDRange(32));
		}
	}

	void send_fill(const Grid& g) {
		send(fill, g.fill);
		for(Own& o : own) {
			vector<float> f(o.cell.size(), 0);
			for(size_t i=0; i<f.size(); i++) if(o.cell[i]>=0) f[i] = g.fill[o.cell[i]];
			send(o.fill, f);
		}
		vector<float> v(6*(size_t)n);
		#pragma omp parallel for
		for(int i=0; i<n; i++) for(int c=0; c<6; c++) v[i+(size_t)n*c] = g.D[6*(size_t)i+c];
		send(D, v);
	}
	void send_grid(const Grid& g, const double h[3]) {
		n = g.nodes;
		{
			vector<int32_t> to(8*(size_t)n), at(4*(size_t)n, 0);
			vector<uint16_t> flag(n, 0);
			for(int i=0; i<n; i++) for(int k=0; k<8; k++) to[i+(size_t)n*k] = i+1;
			for(const int i : g.fixed) flag[i] = 256;
			for(int c=0; c<g.cells; c++) for(int a=0; a<8; a++) {
				const int i = g.edge[c][a/2]+a%2;
				if(g.type[c]!=OWN_TYPE) flag[i] |= 1<<a;
				at[i+(size_t)n*((1-(a>>1&1))+2*(1-(a>>2)))] = c+(a&1);
				for(int e=0; e<4; e++) { // the line of nodes next to this one
					const int l = ((e&1)-(a>>1&1)+1)+3*((e>>1)-(a>>2)+1);
					if(l!=4) to[i+(size_t)n*(l>4 ? l-1 : l)] = g.edge[c][e]+(a&1)+1;
				}
			}
			send(near, to); send(cells, at); send(flags, flag);
		}
		send(type, g.type);
		held = (int)g.sprung.size();
		send(sprung, g.sprung); send(springs, g.springs);
		send(K, g.K); send(Kf, g.Kf);
		send(whole, vector<double>(g.K.begin(), g.K.begin()+576));
		send(whole_f, vector<float>(g.Kf.begin(), g.Kf.begin()+576));
		send_own(g);
		send_fill(g);
		hx=(float)h[0]; hy=(float)h[1]; hz=(float)h[2];
	}
	void send_own(const Grid& g) {
		px=(float)g.per[0]; py=(float)g.per[1]; pz=(float)g.per[2];
		if(g.own.empty()) return;
		vector<int32_t> f;
		for(const int i : g.fixed) f.push_back(i+1);
		anchored = (int)f.size();
		send(fixed, f);
		vector<std::array<int32_t, 2>> color[8]; // cell, its place in g.own
		int next = 0;
		for(int c=0; c<g.cells; c++) if(g.type[c]==OWN_TYPE) {
			const int at=g.cell_at[c], i=at%g.n[0], j=at/g.n[0]%g.n[1], k=at/g.n[0]/g.n[1];
			color[(i&1)+2*(j&1)+4*(k&1)].push_back({c, next++});
		}
		const size_t limit = std::min<size_t>(card->device.getInfo<CL_DEVICE_MAX_MEM_ALLOC_SIZE>(), 512u<<20)/(32*OWN*sizeof(float))*32;
		vector<std::array<int32_t, 2>> all;
		vector<std::array<int, 2>> colors;
		auto flush = [&] {
			if(all.empty()) return;
			own.emplace_back();
			Own& o = own.back();
			o.colors = colors;
			vector<int32_t> e(4*all.size(), 0);
			vector<float> v(OWN*all.size(), 0);
			for(const auto& c : all) o.cell.push_back(c[0]);
			#pragma omp parallel for
			for(size_t i=0; i<all.size(); i++) if(all[i][0]>=0) {
				for(int a=0; a<4; a++) e[4*i+a] = g.edge[all[i][0]][a]+1;
				for(int k=0; k<OWN; k++) v[i/32*32*OWN+32*k+i%32] = g.own[OWN*(size_t)all[i][1]+k];
			}
			send(o.edge, e); send(o.val, v);
			all.clear(); colors.clear();
		};
		for(auto& c : color) for(size_t from=0; from<c.size(); ) {
			if(all.size()+32>limit) flush();
			const size_t count = std::min(c.size()-from, limit-all.size());
			colors.push_back({(int)all.size(), (int)count});
			all.insert(all.end(), c.begin()+from, c.begin()+from+count);
			while(all.size()%32) all.push_back({-1, -1});
			from += count;
		}
		flush();
	}
	void send_bodies(const vector<uint32_t>& of, const vector<int32_t>& from, const vector<uint32_t>& nodes, const vector<std::array<float, 3>>& corners, Level& l, const double h[3]) {
		bodies = l.n;
		// ---- order: similar numbers of neighbors together
		vector<int32_t> order(l.n);
		std::iota(order.begin(), order.end(), 0);
		for(int s=0; s<l.n; s+=2048) std::stable_sort(order.begin()+s, order.begin()+std::min(s+2048, l.n), [&](int a, int b) { return l.ptr[a+1]-l.ptr[a]>l.ptr[b+1]-l.ptr[b]; });
		place.resize(l.n);
		for(int i=0; i<l.n; i++) place[order[i]] = i;
		{
			const uint32_t low = (1u<<27)-1;
			vector<uint32_t> v(n), w;
			vector<int32_t> start(1, 0);
			vector<std::array<float, 3>> c;
			for(int i=0; i<n; i++) v[i] = of[i]==~0u ? of[i] : (uint32_t)place[of[i]&low]|(of[i]&~low);
			for(const int i : order) {
				w.insert(w.end(), nodes.begin()+from[i], nodes.begin()+from[i+1]);
				start.push_back((int32_t)w.size());
				c.push_back(corners[i]);
			}
			send(body, v); send(list, w); send(first, start); send(corner, c);
			hx=(float)(h[0]/l.size); hy=(float)(h[1]/l.size); hz=(float)(h[2]/l.size);
		}
		const int slices = (l.n+31)/32;
		vector<int32_t> at(slices+1, 0);
		for(int s=0; s<slices; s++) { int most = 0; for(int i=32*s; i<std::min(l.n, 32*s+32); i++) most = std::max(most, l.ptr[order[i]+1]-l.ptr[order[i]]); at[s+1] = at[s]+most; }
		vector<int32_t> to(32*(size_t)at[slices], -1);
		for(const Piece& k : pieces) bytes -= size_of(k.val);
		pieces.clear();
		const size_t limit = std::min<size_t>(card->device.getInfo<CL_DEVICE_MAX_MEM_ALLOC_SIZE>(), 512u<<20)/(1152*sizeof(float));
		for(int from=0; from<slices; ) {
			int end = from+1;
			while(end<slices&&(size_t)(at[end+1]-at[from])<=limit) end++;
			vector<float> v((size_t)1152*(at[end]-at[from]), 0);
			#pragma omp parallel for
			for(int s=from; s<end; s++) for(int i=32*s; i<std::min(l.n, 32*s+32); i++) for(int k=l.ptr[order[i]], a=at[s]; k<l.ptr[order[i]+1]; k++, a++) {
				to[32*(size_t)a+i%32] = place[l.col[k]];
				for(int c=0; c<36; c++) v[(size_t)1152*(a-at[from])+32*c+i%32] = l.val[36*(size_t)k+c];
			}
			pieces.push_back({{}, from, end, at[from]});
			send(pieces.back().val, v);
			from = end;
		}
		send(slice, at); send(col, to);
		vector<float> v(36*(size_t)l.n);
		for(int i=0; i<l.n; i++) for(int c=0; c<36; c++) v[(size_t)l.n*c+place[i]] = l.D[36*(size_t)i+c];
		send(bD, v);
	}
	void room() { // for the vectors. The extra nodes at both ends are read, but not used
		const size_t m = 3*((size_t)n+2);
		for(cl::Buffer* v : {&u, &b, &p, &q}) { *v = empty(m*8); queue.enqueueFillBuffer(*v, 0.0, 0, m*8); }
		for(cl::Buffer* v : {&x, &r, &d, &t}) { *v = empty(m*4); queue.enqueueFillBuffer(*v, 0.0f, 0, m*4); }
		for(cl::Buffer* v : {&bx, &br, &bd, &bt}) *v = empty(24*(size_t)bodies);
		sums = empty(128*8);
		product(p, q, true, 0, 1); // the memory is only really taken now
		product(x, t, false, 0, 1);
		queue.finish();
	}
};

struct Multigrid::Impl {
	Grid g;
	vector<Level> levels; // [0] is the first coarse one
	// from the grid to levels[0]
	vector<uint32_t> body;    // per node: the body, and in the upper 5 bits which of the 27 nodes of its block this is. ~0: none
	vector<int32_t> first;    // where the nodes of every body start in ...
	vector<uint32_t> list;    // ... this: the node, and the same 5 bits
	vector<std::array<float, 3>> corner; // from the middle of every body to the first node of its block, times 1/size
	static constexpr double top = 1; // largest eigenvalue of D A, see Grid::weight
	int degree = 2;
	bool ready = false;
	vector<float> x, r, d, t; // of the helper, 3 per node
	const std::function<bool(bool, double)>* watch = nullptr;
	std::unique_ptr<Gpu> gpu;
	void report(bool preparing, double v) { if(watch&&*watch&&!(*watch)(preparing, v)) throw Cancelled(); }

	double h[3];
	static constexpr uint32_t none=~0u, low=(1u<<27)-1;
	std::array<double, 3> position(int32_t place) const {
		const int nx=g.n[0]+1, ny=g.n[1]+1;
		return {(place%nx)*h[0], (place/nx%ny)*h[1], (double)(place/((int64_t)nx*ny))*h[2]};
	}

	void make_grid(const Blocks& b) {
		g = Grid();
		for(int a=0; a<3; a++) { g.n[a] = b.n[a]; h[a] = b.cell[a]; }
		const size_t nx=b.n[0]+1, ny=b.n[1]+1, nz=b.n[2]+1, sy=b.n[0], sz=(size_t)b.n[0]*b.n[1];
		if(nx*ny*nz>=INT32_MAX||b.free>=low) throw std::runtime_error("too many blocks");
		g.id.assign(nx*ny*nz, -1);
		for(size_t q=0; q<g.id.size(); q++) if(b.number[q]>=-1) {
			if(b.number[q]>=0) g.moving.push_back(g.nodes);
			else g.fixed.push_back(g.nodes);
			g.place.push_back((int32_t)q);
			g.id[q] = g.nodes++;
		}
		if(g.moving.size()!=b.free) throw std::runtime_error("wrong numbers of the nodes");
		for(const Blocks::Spring& p : b.springs) { g.sprung.push_back(g.moving.at(p.node)); g.springs.insert(g.springs.end(), p.k.begin(), p.k.end()); }
		for(int k=0; k<b.n[2]; k++) for(int j=0; j<b.n[1]; j++) {
			const size_t before = g.cell_at.size();
			for(int i=0; i<b.n[0]; i++) {
				const size_t c = i+j*sy+k*sz;
				if(!b.solid[c]) continue;
				const size_t q = i+nx*(j+ny*k);
				g.cell_at.push_back((int32_t)c);
				g.edge.push_back({g.id[q], g.id[q+nx], g.id[q+nx*ny], g.id[q+nx*ny+nx]});
				g.type.push_back((uint16_t)(b.cut[c]+1));
			}
			if(g.cell_at.size()>before) { g.color[(j&1)+2*(k&1)].push_back((int)g.row.size()); g.row.push_back((int32_t)before); }
		}
		g.cells = (int)g.cell_at.size();
		g.row.push_back(g.cells);
		for(int a=0; a<3; a++) g.per[a] = 1/h[a];
		make_own(b);
		if(b.cuts.size()>=65535) throw std::runtime_error("too many kinds of blocks");
		g.K.resize(576*(b.cuts.size()+1));
		for(size_t t=0; t<=b.cuts.size(); t++) {
			const double* K = t ? b.cuts[t-1] : b.whole;
			for(int i=0; i<24; i++) for(int j=0; j<24; j++) g.K[576*t+24*i+j] = 0.5*(K[24*i+j]+K[24*j+i]);
		}
		g.Kf.assign(g.K.begin(), g.K.end());
		g.weight.resize(b.cuts.size()+1);
		#pragma omp parallel for schedule(dynamic, 8)
		for(size_t t=0; t<=b.cuts.size(); t++) g.weight[t] = weight_of(&g.K[576*t]);
		set_fill(b.fill);
	}
	static double weight_of(const double* K, int rounds=100, double margin=1.02) { // the largest eigenvalue of (3 x 3 blocks of K)^-1 K
		double D[8][9], v[24], w[24], value=1;
		for(int a=0; a<8; a++) { for(int i=0; i<3; i++) for(int j=0; j<3; j++) D[a][3*i+j] = K[24*(3*a+i)+3*a+j]; invert<3>(D[a]); }
		for(int i=0; i<24; i++) v[i] = std::sin(1+7.3*i);
		for(int k=0; k<rounds; k++) {
			double most = 0;
			for(int i=0; i<24; i++) { w[i] = 0; for(int j=0; j<24; j++) w[i] += K[24*i+j]*v[j]; }
			double up=0, down=0;
			for(int i=0; i<24; i++) up += v[i]*w[i];
			for(int a=0; a<8; a++) for(int i=0; i<3; i++) for(int j=0; j<3; j++) down += v[3*a+i]*K[24*(3*a+i)+3*a+j]*v[3*a+j];
			if(!(down>0)) break;
			value = up/down;
			for(int a=0; a<8; a++) for(int i=0; i<3; i++) { double s = 0; for(int j=0; j<3; j++) s += D[a][3*i+j]*w[3*a+j]; v[3*a+i] = s; most = std::max(most, std::fabs(s)); }
			for(double& x : v) x /= most;
		}
		return std::min(8.0, margin*value);
	}
	void make_own(const Blocks& b) {
		const int lines = (int)g.row.size()-1;
		g.row_own.assign(lines+1, 0);
		if(!b.own) return;
		double Z[24][18]; // deformation -> movement of the corners
		for(int m=0; m<18; m++) {
			double c[8][3] = {};
			if(m<3) c[1<<m][m] = h[m];
			else if(m<6) { static const int pair[3][2] = {{0, 1}, {1, 2}, {0, 2}}; const int p=pair[m-3][0], q=pair[m-3][1]; c[1<<q][p] = 0.5*h[q]; c[1<<p][q] = 0.5*h[p]; }
			else { static const int which[4] = {3, 5, 6, 7}; c[which[(m-6)/3]][m%3] = 1; }
			for(int a=0; a<8; a++) for(int i=0; i<3; i++) { double s = 0; for(int k=0; k<8; k++) s += (__builtin_popcount(k&~a)&1 ? -1 : 1)*c[k][i]; Z[3*a+i][m] = s/8; }
		}
		vector<vector<float>> part(lines); // the numbers of every line
		#pragma omp parallel for schedule(dynamic, 16)
		for(int l=0; l<lines; l++) for(int c=g.row[l]; c<g.row[l+1]; c++) {
			double K[24][24], H[24][18];
			if(!b.own((size_t)g.cell_at[c], K)) continue;
			if(part[l].empty()) part[l].reserve(OWN*(size_t)(g.row[l+1]-c));
			g.type[c] = OWN_TYPE;
			for(int i=0; i<24; i++) for(int m=0; m<18; m++) { double s = 0; for(int j=0; j<24; j++) s += K[i][j]*Z[j][m]; H[i][m] = s; }
			for(int m=0; m<18; m++) for(int n=m; n<18; n++) { double s = 0; for(int i=0; i<24; i++) s += Z[i][m]*H[i][n]; part[l].push_back((float)s); }
		}
		for(int l=0; l<lines; l++) g.row_own[l+1] = g.row_own[l]+(int)(part[l].size()/OWN);
		g.own.resize(OWN*(size_t)g.row_own[lines]);
		g.own_weight.resize(g.row_own[lines]);
		#pragma omp parallel for schedule(dynamic, 16)
		for(int l=0; l<lines; l++) {
			std::copy(part[l].begin(), part[l].end(), g.own.begin()+OWN*(size_t)g.row_own[l]);
			vector<float>().swap(part[l]);
			for(int i=g.row_own[l]; i<g.row_own[l+1]; i++) {
				double K[576];
				expand(&g.own[OWN*(size_t)i], K);
				g.own_weight[i] = (float)weight_of(K, 15, 1.08);
			}
		}
	}
	void expand(const float* own, double K[576]) const {
		for(int j=0; j<24; j++) {
			double u[24]={}, w[18], s[18];
			u[j] = 1;
			to_modes(u, g.per, w);
			own_product(own, w, s);
			from_modes(s, g.per, u);
			for(int i=0; i<24; i++) K[24*i+j] = u[i];
		}
	}
	void set_fill(const float* fill) {
		g.fill.resize(g.cells);
		#pragma omp parallel for
		for(int c=0; c<g.cells; c++) g.fill[c] = fill[g.cell_at[c]];
		// ---- the 3 x 3 block of every node
		vector<double> D(6*(size_t)g.nodes, 0.0);
		for(int k=0; k<4; k++) {
			#pragma omp parallel for schedule(dynamic, 16)
			for(size_t l=0; l<g.color[k].size(); l++) for(int c=g.row[g.color[k][l]], own=g.row_own[g.color[k][l]]; c<g.row[g.color[k][l]+1]; c++) {
				double mine[576];
				const bool is_own = g.type[c]==OWN_TYPE;
				if(is_own) expand(&g.own[OWN*(size_t)own], mine);
				const double* const K = is_own ? mine : &g.K[576*(size_t)g.type[c]];
				const double f = g.fill[c]*(is_own ? g.own_weight[own++] : g.weight[g.type[c]]);
				for(int a=0; a<8; a++) {
					double* d = &D[6*(size_t)(g.edge[c][a/2]+a%2)];
					const int i = 3*a;
					d[0] += f*K[24*i+i]; d[1] += f*K[24*(i+1)+i+1]; d[2] += f*K[24*(i+2)+i+2];
					d[3] += f*K[24*i+i+1]; d[4] += f*K[24*(i+1)+i+2]; d[5] += f*K[24*i+i+2];
				}
			}
		}
		for(size_t i=0; i<g.sprung.size(); i++) for(int c=0; c<6; c++) D[6*(size_t)g.sprung[i]+c] += g.springs[6*i+c];
		g.D.assign(6*(size_t)g.nodes, 0);
		#pragma omp parallel for
		for(int q=0; q<g.nodes; q++) {
			const double* d = &D[6*(size_t)q];
			double a[9] = {d[0], d[3], d[5], d[3], d[1], d[4], d[5], d[4], d[2]};
			invert<3>(a);
			float* o = &g.D[6*(size_t)q];
			o[0]=(float)a[0]; o[1]=(float)a[4]; o[2]=(float)a[8]; o[3]=(float)a[1]; o[4]=(float)a[5]; o[5]=(float)a[2];
		}
		for(const int q : g.fixed) std::fill_n(&g.D[6*(size_t)q], 6, 0.0f);
	}

	// ---- bodies
	void number_bodies(const vector<std::array<int32_t, 3>>& box, vector<int32_t>& root, vector<int32_t>& body, Level& next) { // root: groups of connected nodes, the smallest one names it
		const int n = (int)root.size();
		vector<int32_t> first;
		for(int i=0; i<n; i++) if(root[i]==i) first.push_back(i);
		std::sort(first.begin(), first.end(), [&](int a, int b) { const auto &p=box[a], &q=box[b]; return p[2]!=q[2] ? p[2]<q[2] : p[1]!=q[1] ? p[1]<q[1] : p[0]!=q[0] ? p[0]<q[0] : a<b; });
		body.assign(n, -1);
		next = Level();
		next.n = (int)first.size();
		for(int i=0; i<next.n; i++) { body[first[i]] = i; next.box.push_back(box[first[i]]); }
		for(int i=0; i<n; i++) if(root[i]>=0) body[i] = body[root[i]];
	}
	static int find(vector<int32_t>& root, int i) { while(root[i]!=i) i = root[i] = root[root[i]]; return i; }
	static void join(vector<int32_t>& root, int a, int b) { a = find(root, a); b = find(root, b); if(a<b) root[b] = a; else root[a] = b; }

	void first_bodies() {
		const int nx=g.n[0]+1, ny=g.n[1]+1;
		vector<std::array<int32_t, 3>> box(g.nodes);
		vector<int32_t> root(g.nodes, 0);
		for(const int q : g.fixed) root[q] = -1;
		for(int q=0; q<g.nodes; q++) { const int32_t p = g.place[q]; box[q] = {p%nx/3, p/nx%ny/3, p/(nx*ny)/3}; }
		// ---- bodies: nodes of one block of 3 x 3 x 3 whose cells hang together by whole faces. Cells that only share an edge are a hinge: walls at 45 degrees
		// to the grid consist of them, and as one rigid body they would hide the easiest way to bend
		vector<int32_t> cell_id((size_t)g.n[0]*g.n[1]*g.n[2], -1);
		vector<float> size(g.cells); // how stiff every cell is
		for(int c=0, own=0; c<g.cells; c++) {
			cell_id[g.cell_at[c]] = c;
			double s = 0;
			if(g.type[c]==OWN_TYPE) { const float* k = &g.own[OWN*(size_t)own++]; s = (double)k[0]+k[18]+k[35]; } // the three stretches
			else { const double* k = &g.K[576*(size_t)g.type[c]]; for(int i=0; i<24; i++) s += k[25*i]*0.01*h[0]*h[0]; }
			size[c] = (float)(s*g.fill[c]);
		}
		const int bx=(g.n[0]+3)/3, by=(g.n[1]+3)/3, bz=(g.n[2]+3)/3;
		#pragma omp parallel for collapse(2) schedule(dynamic, 16)
		for(int Z=0; Z<bz; Z++) for(int Y=0; Y<by; Y++) for(int X=0; X<bx; X++) {
			int cell[64], group[64];
			bool any = false;
			for(int l=0; l<64; l++) {
				const int i=3*X-1+l%4, j=3*Y-1+l/4%4, k=3*Z-1+l/16;
				cell[l] = i<0||j<0||k<0||i>=g.n[0]||j>=g.n[1]||k>=g.n[2] ? -1 : cell_id[i+(size_t)g.n[0]*(j+(size_t)g.n[1]*k)];
				group[l] = l;
				any |= cell[l]>=0;
			}
			if(!any) continue;
			auto top_of = [&](int l) { while(group[l]!=l) l = group[l] = group[group[l]]; return l; };
			for(int l=0; l<64; l++) if(cell[l]>=0) {
				const int step[3]={1, 4, 16}, at[3]={l%4, l/4%4, l/16};
				for(int a=0; a<3; a++) if(at[a]<3&&cell[l+step[a]]>=0) { const int p=top_of(l), q=top_of(l+step[a]); group[std::max(p, q)] = std::min(p, q); }
			}
			int leader[64];
			std::fill(leader, leader+64, -1);
			for(int l=0; l<27; l++) {
				const int i=3*X+l%3, j=3*Y+l/3%3, k=3*Z+l/9;
				if(i>g.n[0]||j>g.n[1]||k>g.n[2]) continue;
				const int q = g.id[i+(size_t)nx*(j+(size_t)ny*k)];
				if(q<0||root[q]<0) continue;
				int best = -1;
				for(int a=0; a<8; a++) { const int m = l%3+(a&1)+4*(l/3%3+(a>>1&1))+16*(l/9+(a>>2)); if(cell[m]>=0&&(best<0||size[cell[m]]>size[cell[best]])) best = m; }
				int& first = leader[top_of(best)];
				if(first<0) first = q;
				root[q] = first;
			}
		}
		levels.assign(1, {});
		Level& l = levels[0];
		vector<int32_t> of;
		number_bodies(box, root, of, l);
		l.size = 1.2*std::cbrt(h[0]*h[1]*h[2]);
		l.middle.assign(l.n, {});
		first.assign(l.n+1, 0);
		body.assign(g.nodes, none);
		for(int q=0; q<g.nodes; q++) if(of[q]>=0) {
			const auto p = position(g.place[q]);
			first[of[q]+1]++;
			for(int a=0; a<3; a++) l.middle[of[q]][a] += p[a];
		}
		corner.resize(l.n);
		for(int i=0; i<l.n; i++) for(int a=0; a<3; a++) { l.middle[i][a] /= first[i+1]; corner[i][a] = (float)((3*l.box[i][a]*h[a]-l.middle[i][a])/l.size); }
		for(int i=0; i<l.n; i++) first[i+1] += first[i];
		list.resize(first[l.n]);
		vector<int32_t> next(first.begin(), first.end()-1);
		for(int q=0; q<g.nodes; q++) if(of[q]>=0) {
			const int p = g.place[q];
			const uint32_t digits = (uint32_t)(p%nx%3+3*(p/nx%ny%3)+9*(p/(nx*ny)%3))<<27;
			body[q] = (uint32_t)of[q]|digits;
			list[next[of[q]]++] = (uint32_t)q|digits;
		}
	}

	// ---- matrix of the first coarse level
	void first_matrix() {
		Level& l = levels[0];
		const int nx=g.n[0]+1, ny=g.n[1]+1;
		const size_t sy=g.n[0], sz=(size_t)g.n[0]*g.n[1];
		if(g.id.empty()) { g.id.assign((size_t)nx*ny*(g.n[2]+1), -1); for(int q=0; q<g.nodes; q++) g.id[g.place[q]] = q; }
		vector<int32_t> cell_id(sz*g.n[2], -1);
		for(int c=0; c<g.cells; c++) cell_id[g.cell_at[c]] = c;
		vector<int32_t> own_id;
		if(!g.own.empty()) { own_id.resize(g.cells); int next = 0; for(int c=0; c<g.cells; c++) own_id[c] = g.type[c]==OWN_TYPE ? next++ : -1; }
		vector<int32_t> spring_id;
		if(!g.sprung.empty()) { spring_id.assign(g.nodes, -1); for(size_t i=0; i<g.sprung.size(); i++) spring_id[g.sprung[i]] = (int32_t)i; }
		auto spring = [&](int q, const Six* in, Six* out) { // out += forces of its springs
			if(q<0||spring_id.empty()||spring_id[q]<0) return;
			const double* const k = &g.springs[6*(size_t)spring_id[q]];
			static const int which[3][3] = {{0, 3, 5}, {3, 1, 4}, {5, 4, 2}};
			for(int r=0; r<3; r++) for(int c=0; c<3; c++) { out[r].a += k[which[r][c]]*in[c].a; out[r].b += k[which[r][c]]*in[c].b; }
		};
		const int bx=(g.n[0]+3)/3, by=(g.n[1]+3)/3, bz=(g.n[2]+3)/3;
		vector<int32_t> first((size_t)bx*by*bz+1, 0);
		for(const auto& b : l.box) first[b[0]+(size_t)bx*(b[1]+(size_t)by*b[2])+1]++;
		for(size_t i=1; i<first.size(); i++) first[i] += first[i-1];
		const double relax = 4.0/3/top;
		typedef std::array<Six, 125*3> Shape; // how the nodes around a body follow it
		vector<Shape> layer[2];
		int start[2] = {0, 0};
		struct Link { int32_t to; std::array<double, 36> v; }; // by columns: v[6*g+r], r: movement of "to", g: of this one
		vector<vector<Link>> links(l.n);
		for(int z=0; z<bz; z++) {
			const int from=first[(size_t)bx*by*z], to=first[(size_t)bx*by*(z+1)];
			std::swap(layer[0], layer[1]);
			start[0] = start[1];
			start[1] = from;
			layer[1].resize(to-from);
			#pragma omp parallel
			{
				vector<Six> W(343*3);
				#pragma omp for schedule(dynamic, 8)
				for(int I=from; I<to; I++) {
					Shape& S = layer[1][I-from];
					memset((void*)S.data(), 0, sizeof(Shape));
					const auto b = l.box[I];
					const int o[3] = {3*b[0]-1, 3*b[1]-1, 3*b[2]-1};
					auto node = [&](int i, int j, int k) { return i<0||j<0||k<0||i>g.n[0]||j>g.n[1]||k>g.n[2] ? -1 : g.id[i+(size_t)nx*(j+(size_t)ny*k)]; };
					for(int k=1; k<4; k++) for(int j=1; j<4; j++) for(int i=1; i<4; i++) {
						const int q = node(o[0]+i, o[1]+j, o[2]+k);
						if(q<0||body[q]==none||(int)(body[q]&low)!=I) continue;
						const auto p = position(g.place[q]);
						const double a[3] = {(p[0]-l.middle[I][0])/l.size, (p[1]-l.middle[I][1])/l.size, (p[2]-l.middle[I][2])/l.size};
						double* s = (double*)&S[3*(i+5*(j+5*k))];
						s[0]=1; s[4]=a[2]; s[5]=-a[1];
						s[8+1]=1; s[8+3]=-a[2]; s[8+5]=a[0];
						s[16+2]=1; s[16+3]=a[1]; s[16+4]=-a[0];
					}
					std::array<Six, 125*3> A;
					memset((void*)A.data(), 0, sizeof(A));
					for(int k=0; k<4; k++) for(int j=0; j<4; j++) for(int i=0; i<4; i++) { // cells around
						const int ci=o[0]+i, cj=o[1]+j, ck=o[2]+k;
						if(ci<0||cj<0||ck<0||ci>=g.n[0]||cj>=g.n[1]||ck>=g.n[2]) continue;
						const int c = cell_id[ci+cj*sy+ck*sz];
						if(c<0) continue;
						const Six* in[8]; Six* out[8];
						for(int a=0; a<8; a++) { const int at = 3*(i+(a&1)+5*(j+(a>>1&1)+5*(k+(a>>2)))); in[a] = &S[at]; out[a] = &A[at]; }
						if(g.type[c]==OWN_TYPE) own_product6(&g.own[OWN*(size_t)own_id[c]], g.per, g.fill[c], in, out);
						else cell_product6(&g.K[576*(size_t)g.type[c]], g.fill[c], in, out);
					}
					for(int k=0; k<5; k++) for(int j=0; j<5; j++) for(int i=0; i<5; i++) {
						const int q=node(o[0]+i, o[1]+j, o[2]+k), at=3*(i+5*(j+5*k));
						if(q<0) continue;
						spring(q, &S[at], &A[at]);
						const float* D = &g.D[6*(size_t)q];
						static const int which[3][3] = {{0, 3, 5}, {3, 1, 4}, {5, 4, 2}};
						for(int r=0; r<3; r++) for(int c=0; c<3; c++) { const double w = relax*D[which[r][c]]; S[at+r].a -= w*A[at+c].a; S[at+r].b -= w*A[at+c].b; }
					}
				}
				#pragma omp for schedule(dynamic, 8)
				for(int I=from; I<to; I++) {
					const Shape& S = layer[1][I-from];
					const auto b = l.box[I];
					memset((void*)W.data(), 0, sizeof(Six)*W.size());
					for(int k=-1; k<5; k++) for(int j=-1; j<5; j++) for(int i=-1; i<5; i++) { // cells around
						const int ci=3*b[0]+i-1, cj=3*b[1]+j-1, ck=3*b[2]+k-1;
						if(ci<0||cj<0||ck<0||ci>=g.n[0]||cj>=g.n[1]||ck>=g.n[2]) continue;
						const int c = cell_id[ci+cj*sy+ck*sz];
						if(c<0) continue;
						const Six* in[8]; Six* out[8];
						static const Six none[3] = {};
						for(int a=0; a<8; a++) {
							const int u=i+(a&1), v=j+(a>>1&1), w=k+(a>>2); // node in the 5 x 5 x 5 of S
							in[a] = u<0||v<0||w<0||u>=5||v>=5||w>=5 ? none : &S[3*(u+5*(v+5*w))];
							out[a] = &W[3*(u+1+7*(v+1+7*(w+1)))];
						}
						if(g.type[c]==OWN_TYPE) own_product6(&g.own[OWN*(size_t)own_id[c]], g.per, g.fill[c], in, out);
						else cell_product6(&g.K[576*(size_t)g.type[c]], g.fill[c], in, out);
					}
					if(!spring_id.empty()) for(int k=0; k<5; k++) for(int j=0; j<5; j++) for(int i=0; i<5; i++) {
						const int x=3*b[0]-1+i, y=3*b[1]-1+j, z=3*b[2]-1+k;
						if(x>=0&&y>=0&&z>=0&&x<=g.n[0]&&y<=g.n[1]&&z<=g.n[2]) spring(g.id[x+(size_t)nx*(y+(size_t)ny*z)], &S[3*(i+5*(j+5*k))], &W[3*(i+1+7*(j+1+7*(k+1)))]);
					}
					for(int dz=-1; dz<=0; dz++) for(int dy=-1; dy<=1; dy++) for(int dx=-1; dx<=1; dx++) {
						if(dz==0&&(dy>0||(dy==0&&dx>0))) continue;
						const int X=b[0]+dx, Y=b[1]+dy, Z=b[2]+dz;
						if(X<0||Y<0||Z<0||X>=bx||Y>=by) continue;
						const size_t q = X+(size_t)bx*(Y+(size_t)by*Z);
						for(int J=first[q]; J<first[q+1]&&J<=I; J++) {
							const Shape& T = layer[dz+1][J-start[dz+1]];
							double out[6][8] __attribute__((aligned(32))) = {};
							for(int k=0; k<5; k++) for(int j=0; j<5; j++) { // nodes of T: 0..4 is -1..3 from its box
								const int w=k+1+3*dz, v=j+1+3*dy;
								if(w<0||w>=7||v<0||v>=7) continue;
								const int u0=std::max(0, -(1+3*dx)), u1=std::min(5, 7-(1+3*dx));
								outer6(&T[3*(u0+5*(j+5*k))], &W[3*(u0+1+3*dx+7*(v+7*w))], 3*(u1-u0), out);
							}
							Link link;
							link.to = J;
							bool any = false;
							for(int r=0; r<6; r++) for(int c=0; c<6; c++) { const double v = out[r][c]; link.v[6*c+r] = v; any |= v!=0; }
							if(any||J==I) links[I].push_back(link);
						}
					}
				}
			}
			report(true, 0.1+0.7*(z+1)/bz);
		}
		vector<int32_t>().swap(g.id); // up to 4 bytes for every place in the box, even if most of it is empty
		// ---- both halves
		l.ptr.assign(l.n+1, 0);
		for(int i=0; i<l.n; i++) for(const Link& k : links[i]) { l.ptr[i+1]++; if(k.to!=i) l.ptr[k.to+1]++; }
		for(int i=0; i<l.n; i++) l.ptr[i+1] += l.ptr[i];
		l.col.resize(l.ptr[l.n]);
		l.exact.resize(36*(size_t)l.ptr[l.n]);
		vector<int32_t> at(l.ptr.begin(), l.ptr.end()-1);
		for(int i=0; i<l.n; i++) {
			for(const Link& k : links[i]) { // columns: this one
				// v[6*c+r] = value(row r of "to", column c of i)
				const int a = at[k.to]++;
				l.col[a] = i;
				memcpy(&l.exact[36*(size_t)a], k.v.data(), sizeof(k.v));
				if(k.to==i) continue;
				const int b = at[i]++;
				l.col[b] = k.to;
				for(int r=0; r<6; r++) for(int c=0; c<6; c++) l.exact[36*(size_t)b+6*r+c] = k.v[6*c+r];
			}
			vector<Link>().swap(links[i]);
		}
	}

	static void diagonal(Level& l) {
		l.D.resize(36*(size_t)l.n);
		#pragma omp parallel for if(l.n>800)
		for(int i=0; i<l.n; i++) for(int k=l.ptr[i]; k<l.ptr[i+1]; k++) if(l.col[k]==i) {
			double a[36];
			for(int r=0; r<6; r++) for(int c=0; c<6; c++) a[6*r+c] = 0.5*(l.exact[36*(size_t)k+6*c+r]+l.exact[36*(size_t)k+6*r+c]);
			invert<6>(a);
			for(int c=0; c<36; c++) l.D[36*(size_t)i+c] = (float)a[c];
		}
		l.x.assign(6*(size_t)l.n, 0); l.r = l.d = l.t = l.x;
	}
	static void divide(const Level& l, const float* r, float* d, float a, float b) { // d = a d + b D r
		#pragma omp parallel for if(l.n>800)
		for(int i=0; i<l.n; i++) { float z[6]; times_D6(&l.D[36*(size_t)i], r+6*(size_t)i, z); for(int c=0; c<6; c++) d[6*(size_t)i+c] = a*d[6*(size_t)i+c]+b*z[c]; }
	}
	template<class A, class D> static double largest(size_t n, const A& apply, const D& divide) { // largest eigenvalue of D A (Lanczos). A few soft or stiff cells can have a much larger one than the rest: simple repeated multiplying would miss it
		vector<float> v(n), z(n), p(n, 0), q(n);
		uint32_t s = 1;
		for(float& f : v) { s = s*1664525u+1013904223u; f = (float)(s>>8)/(1<<24)-0.5f; }
		auto dot = [&](const vector<float>& a, const vector<float>& b) { double t = 0;
			#pragma omp parallel for reduction(+:t)
			for(size_t i=0; i<n; i++) t += (double)a[i]*b[i];
			return t; };
		vector<double> main, side; // of the small matrix with the same extreme eigenvalues
		double rz=0, last=0;
		for(int k=0; k<20; k++) {
			divide(v.data(), z.data(), 0.0f, 1.0f);
			const double now=dot(v, z), beta=k ? now/rz : 0;
			if(!(now>0)||(k&&now<1e-12*rz)) break;
			#pragma omp parallel for
			for(size_t i=0; i<n; i++) p[i] = z[i]+(float)beta*p[i];
			apply(p.data(), q.data());
			const double pq = dot(p, q);
			if(!(pq>0)) break;
			const double step = now/pq;
			main.push_back(1/step+(k ? beta/last : 0));
			if(k) side.push_back(beta/(last*last));
			#pragma omp parallel for
			for(size_t i=0; i<n; i++) v[i] -= (float)step*q[i];
			rz = now;
			last = step;
		}
		double lo=0, hi=0;
		for(size_t i=0; i<main.size(); i++) hi = std::max(hi, main[i]+(i ? std::sqrt(side[i-1]) : 0)+(i<side.size() ? std::sqrt(side[i]) : 0));
		for(int k=0; k<40; k++) { // is everything below the middle?
			const double m = 0.5*(lo+hi);
			double d = 1;
			bool below = true;
			for(size_t i=0; i<main.size()&&below; i++) { d = m-main[i]-(i ? side[i-1]/d : 0); below = d>0; }
			(below ? hi : lo) = m;
		}
		return hi>0 ? 1.1*hi : 1;
	}

	bool next_level() { // from levels.back()
		levels.emplace_back();
		Level& l = levels[levels.size()-2];
		vector<std::array<int32_t, 3>> box(l.n);
		vector<int32_t> root(l.n);
		std::iota(root.begin(), root.end(), 0);
		for(int i=0; i<l.n; i++) box[i] = {l.box[i][0]/3, l.box[i][1]/3, l.box[i][2]/3};
		for(int i=0; i<l.n; i++) for(int k=l.ptr[i]; k<l.ptr[i+1]; k++) if(box[l.col[k]]==box[i]) join(root, i, l.col[k]);
		for(int i=0; i<l.n; i++) root[i] = find(root, i);
		Level& m = levels.back();
		number_bodies(box, root, l.body, m);
		if(m.n>=l.n) { levels.pop_back(); return false; }
		m.size = 3*l.size;
		m.middle.assign(m.n, {});
		vector<int> count(m.n, 0);
		for(int i=0; i<l.n; i++) { count[l.body[i]]++; for(int a=0; a<3; a++) m.middle[l.body[i]][a] += l.middle[i][a]; }
		for(int i=0; i<m.n; i++) for(int a=0; a<3; a++) m.middle[i][a] /= count[i];
		l.arm.resize(l.n);
		for(int i=0; i<l.n; i++) for(int a=0; a<3; a++) l.arm[i][a] = (float)((l.middle[i][a]-m.middle[l.body[i]][a])/m.size);
		l.turn = (float)(l.size/m.size);
		// ---- P = (1 - relax D A) T, then P' A P
		typedef std::array<double, 36> Block; // by rows here
		typedef vector<std::pair<int32_t, Block>> Row;
		vector<Row> P(l.n), Q(l.n);
		const double relax = 4.0/3/l.top;
		auto tentative = [&](int i, Block& t) { // row: movement here, column: of the body
			t.fill(0);
			const auto& a = l.arm[i];
			for(int r=0; r<3; r++) { t[6*r+r] = 1; t[6*(r+3)+r+3] = l.turn; }
			t[4]=a[2]; t[5]=-a[1]; t[6+3]=-a[2]; t[6+5]=a[0]; t[12+3]=a[1]; t[12+4]=-a[0];
		};
		auto slot = [](Row& row, int32_t j) -> Block& { for(auto& e : row) if(e.first==j) return e.second; row.push_back({j, {}}); row.back().second.fill(0); return row.back().second; };
		#pragma omp parallel for schedule(dynamic, 32)
		for(int i=0; i<l.n; i++) {
			Row sum;
			Block t;
			for(int k=l.ptr[i]; k<l.ptr[i+1]; k++) {
				const int j = l.col[k];
				tentative(j, t);
				Block& o = slot(sum, l.body[j]);
				const double* v = &l.exact[36*(size_t)k];
				for(int r=0; r<6; r++) for(int g=0; g<6; g++) for(int c=0; c<6; c++) o[6*r+c] += v[6*g+r]*t[6*g+c];
			}
			tentative(i, t);
			slot(P[i], l.body[i]) = t;
			for(auto& e : sum) { Block& o = slot(P[i], e.first); for(int r=0; r<6; r++) for(int g=0; g<6; g++) { const double w = relax*l.D[36*(size_t)i+6*g+r]; for(int c=0; c<6; c++) o[6*r+c] -= w*e.second[6*g+c]; } }
		}
		#pragma omp parallel for schedule(dynamic, 32)
		for(int i=0; i<l.n; i++) for(int k=l.ptr[i]; k<l.ptr[i+1]; k++) {
			const double* v = &l.exact[36*(size_t)k];
			for(const auto& e : P[l.col[k]]) {
				Block& o = slot(Q[i], e.first);
				for(int r=0; r<6; r++) for(int g=0; g<6; g++) { const double w = v[6*g+r]; for(int c=0; c<6; c++) o[6*r+c] += w*e.second[6*g+c]; }
			}
		}
		vector<vector<std::pair<int32_t, const Block*>>> from(m.n);
		for(int i=0; i<l.n; i++) for(const auto& e : P[i]) from[e.first].push_back({i, &e.second});
		vector<Row> A(m.n);
		#pragma omp parallel for schedule(dynamic, 4)
		for(int a=0; a<m.n; a++) {
			for(const auto& f : from[a]) for(const auto& e : Q[f.first]) {
				Block& o = slot(A[a], e.first);
				const Block &p=*f.second, &q=e.second;
				for(int g=0; g<6; g++) for(int r=0; r<6; r++) { const double w = p[6*g+r]; for(int c=0; c<6; c++) o[6*r+c] += w*q[6*g+c]; }
			}
			std::sort(A[a].begin(), A[a].end(), [](const auto& x, const auto& y) { return x.first<y.first; });
		}
		m.ptr.assign(1, 0);
		for(const Row& r : A) m.ptr.push_back(m.ptr.back()+(int)r.size());
		m.exact.resize(36*(size_t)m.ptr.back());
		for(int i=0; i<m.n; i++) for(const auto& e : A[i]) { const size_t k = m.col.size(); m.col.push_back(e.first); for(int r=0; r<6; r++) for(int c=0; c<6; c++) m.exact[36*k+6*c+r] = e.second[6*r+c]; }
		return true;
	}
	static void factorize(Level& l) { // of the last level
		const int n = 6*l.n;
		vector<double>& L = l.factor;
		L.assign((size_t)n*n, 0);
		for(int i=0; i<l.n; i++) for(int k=l.ptr[i]; k<l.ptr[i+1]; k++) for(int r=0; r<6; r++) for(int c=0; c<6; c++) L[(size_t)(6*i+r)*n+6*l.col[k]+c] = l.exact[36*(size_t)k+6*c+r];
		for(int j=0; j<n; j++) {
			double* a = &L[(size_t)j*n];
			const double d = a[j];
			double p = d;
			for(int k=0; k<j; k++) p -= a[k]*a[k];
			const bool dead = !(p>1e-7*d)||!(d>0);
			a[j] = dead ? 0 : 1/std::sqrt(p); // the inverse
			#pragma omp parallel for schedule(static) if(n-j>200)
			for(int i=j+1; i<n; i++) {
				double* b = &L[(size_t)i*n];
				if(dead) { b[j] = 0; continue; }
				double s = b[j];
				#pragma omp simd reduction(-:s)
				for(int k=0; k<j; k++) s -= b[k]*a[k];
				b[j] = s*a[j];
			}
		}
	}

	void coarse_levels() {
		if(levels.empty()) first_bodies();
		else levels.resize(1);
		report(true, 0.1);
		first_matrix();
		while(true) {
			Level& l = levels.back();
			diagonal(l);
			l.val.assign(l.exact.begin(), l.exact.end());
			if(l.n<=150||levels.size()>8) break;
			l.top = largest(6*(size_t)l.n, [&](const float* x, float* y) { multiply(l, x, y); }, [&](const float* r, float* d, float a, float b) { divide(l, r, d, a, b); });
			if(!next_level()) break;
			vector<double>().swap(levels[levels.size()-2].exact);
			report(true, std::min(0.98, 0.85+0.05*levels.size()));
		}
		factorize(levels.back());
		vector<double>().swap(levels.back().exact);
		report(true, 1);
	}

	// ---- one round of the helper. In: r. Out: x. Both are changed
	double spread=20, coarse_spread=30; // the smoother takes care of eigenvalues from top/spread
	template<class A, class D> static void smooth(int steps, double top, double spread, size_t n, float* x, float* r, float* d, float* t, const A& apply, const D& divide, bool last) { // Chebyshev. "last": r is needed afterwards
		const double hi=top, lo=top/spread, mid=0.5*(hi+lo), half=0.5*(hi-lo), sigma=mid/half;
		double rho = 1/sigma;
		for(int s=0; s<steps; s++) {
			const double next = 1/(2*sigma-rho);
			const float a=s ? (float)(next*rho) : 0, b=s ? (float)(2*next/half) : (float)(1/mid);
			if(s) rho = next;
			divide(r, d, a, b); // d = a d + b D r
			#pragma omp parallel for if(n>6000)
			for(size_t i=0; i<n; i++) x[i] += d[i];
			if(s==steps-1&&!last) return;
			apply(d, t);
			#pragma omp parallel for if(n>6000)
			for(size_t i=0; i<n; i++) r[i] -= t[i];
		}
	}
	int coarse_degree = 5; // cheap there, and large parts with thin walls need fewer steps: 65 instead of 124
	void down(size_t k) { // forces from l.r to the bodies of the next level
		Level &l=levels[k], &m=levels[k+1];
		std::fill(m.r.begin(), m.r.end(), 0.0f);
		for(int i=0; i<l.n; i++) {
			const float* v = &l.r[6*(size_t)i];
			float* o = &m.r[6*(size_t)l.body[i]];
			const auto& a = l.arm[i];
			for(int c=0; c<3; c++) { o[c] += v[c]; o[c+3] += l.turn*v[c+3]; }
			o[3] += a[1]*v[2]-a[2]*v[1]; o[4] += a[2]*v[0]-a[0]*v[2]; o[5] += a[0]*v[1]-a[1]*v[0];
		}
	}
	void up(size_t k) { // their movements to l.d
		Level &l=levels[k], &m=levels[k+1];
		for(int i=0; i<l.n; i++) {
			const float* u = &m.x[6*(size_t)l.body[i]];
			float* o = &l.d[6*(size_t)i];
			const auto& a = l.arm[i];
			o[0] = u[0]+u[4]*a[2]-u[5]*a[1]; o[1] = u[1]+u[5]*a[0]-u[3]*a[2]; o[2] = u[2]+u[3]*a[1]-u[4]*a[0];
			for(int c=3; c<6; c++) o[c] = l.turn*u[c];
		}
	}
	void cycle(size_t k) {
		Level& l = levels[k];
		const size_t n = 6*(size_t)l.n;
		std::fill(l.x.begin(), l.x.end(), 0.0f);
		if(k+1==levels.size()) {
			vector<double> y(n);
			const double* L = l.factor.data();
			for(size_t i=0; i<n; i++) { double s = l.r[i]; const double* a = L+i*n; for(size_t j=0; j<i; j++) s -= a[j]*y[j]; y[i] = s*a[i]; }
			for(size_t i=n; i-->0; ) { const double v = y[i] *= L[i*n+i]; const double* a = L+i*n; for(size_t j=0; j<i; j++) y[j] -= a[j]*v; }
			for(size_t i=0; i<n; i++) l.x[i] = (float)y[i];
			return;
		}
		auto apply = [&](const float* x, float* y) { multiply(l, x, y); };
		auto divide = [&](const float* r, float* d, float a, float b) { this->divide(l, r, d, a, b); };
		const float relax = (float)(4.0/3/l.top);
		smooth(coarse_degree, l.top, coarse_spread, n, l.x.data(), l.r.data(), l.d.data(), l.t.data(), apply, divide, true);
		divide(l.r.data(), l.d.data(), 0, 1);
		apply(l.d.data(), l.t.data());
		for(size_t i=0; i<n; i++) l.t[i] = l.r[i]-relax*l.t[i];
		l.r.swap(l.t);
		down(k);
		l.r.swap(l.t);
		cycle(k+1);
		up(k);
		apply(l.d.data(), l.t.data());
		divide(l.t.data(), l.d.data(), 1, -relax);
		for(size_t i=0; i<n; i++) l.x[i] += l.d[i];
		apply(l.d.data(), l.t.data());
		for(size_t i=0; i<n; i++) l.r[i] -= l.t[i];
		smooth(coarse_degree, l.top, coarse_spread, n, l.x.data(), l.r.data(), l.d.data(), l.t.data(), apply, divide, false);
	}
	void arm(uint32_t code, int i, float a[3]) const { // from the middle of body i to a node, times 1/size
		const int k = code>>27;
		const double s = 1/levels[0].size;
		a[0] = corner[i][0]+(float)(k%3*h[0]*s); a[1] = corner[i][1]+(float)(k/3%3*h[1]*s); a[2] = corner[i][2]+(float)(k/9*h[2]*s);
	}
	void help() { // x = about A^-1 r
		const size_t n = 3*(size_t)g.nodes;
		#pragma omp parallel for
		for(size_t i=0; i<n; i++) x[i] = 0;
		auto apply = [&](const float* x, float* y) { multiply(g, g.Kf, x, y); };
		auto divide = [&](const float* r, float* d, float a, float b) {
			#pragma omp parallel for
			for(int i=0; i<g.nodes; i++) { float z[3]; times_D(&g.D[6*(size_t)i], r+3*(size_t)i, z); for(int c=0; c<3; c++) d[3*(size_t)i+c] = a*d[3*(size_t)i+c]+b*z[c]; }
		};
		Level& m = levels[0];
		const float relax = (float)(4.0/3/top);
		smooth(degree, top, spread, n, x.data(), r.data(), d.data(), t.data(), apply, divide, true);
		divide(r.data(), d.data(), 0, 1);
		apply(d.data(), t.data());
		#pragma omp parallel for
		for(int i=0; i<m.n; i++) {
			float o[6]={}, a[3], v[3];
			for(int k=first[i]; k<first[i+1]; k++) {
				const size_t q = 3*(size_t)(list[k]&low);
				for(int c=0; c<3; c++) v[c] = r[q+c]-relax*t[q+c];
				arm(list[k], i, a);
				for(int c=0; c<3; c++) o[c] += v[c];
				o[3] += a[1]*v[2]-a[2]*v[1]; o[4] += a[2]*v[0]-a[0]*v[2]; o[5] += a[0]*v[1]-a[1]*v[0];
			}
			memcpy(&m.r[6*(size_t)i], o, sizeof(o));
		}
		cycle(0);
		#pragma omp parallel for
		for(int i=0; i<g.nodes; i++) {
			float* o = &d[3*(size_t)i];
			if(body[i]==none) { o[0] = o[1] = o[2] = 0; continue; }
			const int b = (int)(body[i]&low);
			const float* u = &m.x[6*(size_t)b];
			float a[3];
			arm(body[i], b, a);
			o[0] = u[0]+u[4]*a[2]-u[5]*a[1]; o[1] = u[1]+u[5]*a[0]-u[3]*a[2]; o[2] = u[2]+u[3]*a[1]-u[4]*a[0];
		}
		apply(d.data(), t.data());
		divide(t.data(), d.data(), 1, -relax);
		#pragma omp parallel for
		for(size_t i=0; i<n; i++) x[i] += d[i];
		apply(d.data(), t.data());
		#pragma omp parallel for
		for(size_t i=0; i<n; i++) r[i] -= t[i];
		smooth(degree, top, spread, n, x.data(), r.data(), d.data(), t.data(), apply, divide, false);
	}

	void help_gpu() {
		Gpu& c = *gpu;
		const int n=c.n, m=c.bodies;
		Level& l = levels[0];
		auto chebyshev = [&](int steps, double top, double spread, bool last, const auto& divide, const auto& subtract) { // see smooth
			const double hi=top, lo=top/spread, mid=0.5*(hi+lo), half=0.5*(hi-lo), sigma=mid/half;
			double rho = 1/sigma;
			for(int s=0; s<steps; s++) {
				const double next = 1/(2*sigma-rho);
				divide(s, s ? (float)(next*rho) : 0.0f, s ? (float)(2*next/half) : (float)(1/mid));
				if(s) rho = next;
				if(s<steps-1||last) subtract();
			}
		};
		auto divide = [&](int, float a, float b) { c.run(c.divide, n, c.D, c.r, c.d, c.x, n, a, b); };
		auto subtract = [&] { c.product(c.d, c.r, false, 1, -1); };
		const float relax = (float)(4.0/3/top);
		chebyshev(degree, top, spread, true, divide, subtract);
		c.run(c.only_divide, n, c.D, c.r, c.d, n, 0.0f, 1.0f);
		c.product(c.d, c.t, false, 0, 1);
		c.run(c.gather, m, c.first, c.list, c.corner, c.r, c.t, c.br, m, relax, c.hx, c.hy, c.hz);
		c.move.resize(6*(size_t)m);
		auto read = [&](const cl::Buffer& from, vector<float>& to) {
			c.queue.enqueueReadBuffer(from, CL_TRUE, 0, 24*(size_t)m, c.move.data());
			for(int i=0; i<m; i++) memcpy(&to[6*(size_t)i], &c.move[6*(size_t)c.place[i]], 24);
		};
		auto write = [&](const vector<float>& from, const cl::Buffer& to) {
			for(int i=0; i<m; i++) memcpy(&c.move[6*(size_t)c.place[i]], &from[6*(size_t)i], 24);
			c.queue.enqueueWriteBuffer(to, CL_TRUE, 0, 24*(size_t)m, c.move.data());
		};
		if(levels.size()==1) { read(c.br, l.r); cycle(0); write(l.x, c.bx); }
		else {
			auto body_divide = [&](int s, float a, float b) { c.run(c.body_divide, m, c.bD, c.br, c.bd, c.bx, m, a, b, s ? 1 : 2); };
			auto body_divide2 = [&](int, float a, float b) { c.run(c.body_divide, m, c.bD, c.br, c.bd, c.bx, m, a, b, 1); };
			auto body_subtract = [&] { c.product_bodies(c.bd, c.br, 1, -1); };
			const float relax = (float)(4.0/3/l.top);
			chebyshev(coarse_degree, l.top, coarse_spread, true, body_divide, body_subtract);
			c.run(c.body_divide, m, c.bD, c.br, c.bd, c.bx, m, 0.0f, 1.0f, 0);
			c.queue.enqueueCopyBuffer(c.br, c.bt, 0, 0, 24*(size_t)m);
			c.product_bodies(c.bd, c.bt, 1, -relax);
			read(c.bt, l.r);
			down(0);
			cycle(1);
			up(0);
			write(l.d, c.bd);
			c.product_bodies(c.bd, c.bt, 0, 1);
			c.run(c.body_divide, m, c.bD, c.bt, c.bd, c.bx, m, 1.0f, -relax, 1);
			c.product_bodies(c.bd, c.br, 1, -1);
			chebyshev(coarse_degree, l.top, coarse_spread, false, body_divide2, body_subtract);
		}
		c.run(c.spread, n, c.body, c.corner, c.bx, c.d, n, c.hx, c.hy, c.hz);
		c.product(c.d, c.t, false, 0, 1);
		c.run(c.divide, n, c.D, c.t, c.d, c.x, n, 1.0f, -relax);
		c.product(c.d, c.r, false, 1, -1);
		chebyshev(degree, top, spread, false, divide, subtract);
	}
	void solve_gpu(const vector<double>& rhs, vector<double>& out, int& steps, double& error, double wanted, int most) {
		Gpu& c = *gpu;
		const int n = 3*(c.n+2);
		vector<double> v(n, 0.0);
		const bool begin = out.size()==rhs.size();
		if(begin) for(size_t f=0; f<g.moving.size(); f++) for(int k=0; k<3; k++) v[3*((size_t)g.moving[f]+1)+k] = out[3*f+k];
		c.queue.enqueueWriteBuffer(c.u, CL_TRUE, 0, 8*(size_t)n, v.data());
		for(size_t f=0; f<g.moving.size(); f++) for(int k=0; k<3; k++) v[3*((size_t)g.moving[f]+1)+k] = rhs[3*f+k];
		c.queue.enqueueWriteBuffer(c.b, CL_TRUE, 0, 8*(size_t)n, v.data());
		const double all = std::sqrt(c.total(c.dot_dd, c.b, c.b, n));
		if(begin) c.product(c.u, c.b, true, 1, -1);
		double rz=0, rr=std::sqrt(c.total(c.dot_dd, c.b, c.b, n));
		steps = 0;
		error = all>0 ? rr/all : 0;
		while(error>wanted&&steps<most) {
			report(false, error);
			c.run(c.start, n, c.x, c.b, c.r, n, (float)(1/rr));
			help_gpu();
			const double now=c.total(c.dot_df, c.b, c.x, n)*rr, beta=steps ? now/rz : 0;
			rz = now;
			c.run(c.direction, n, c.p, c.x, n, rr, beta);
			c.product(c.p, c.q, true, 0, 1);
			const double pq=c.total(c.dot_dd, c.p, c.q, n), a=rz/pq;
			if(!(pq>0)||!(rz>0)) break;
			rr = std::sqrt(c.total(c.forward, c.u, c.b, c.p, c.q, n, a));
			error = rr/all;
			steps++;
		}
		c.queue.enqueueReadBuffer(c.u, CL_TRUE, 0, 8*(size_t)n, v.data());
		out.resize(rhs.size());
		for(size_t f=0; f<g.moving.size(); f++) for(int k=0; k<3; k++) out[3*f+k] = v[3*((size_t)g.moving[f]+1)+k];
	}
	template<class F> bool on_card(const F& work) { // false: that didn't work, use the processor from now on
		try { work(); return true; }
		catch(const cl::Error& e) { fprintf(stderr, "Graphics card not usable (%s, %d), using the processor.\n", e.what(), e.err()); }
		catch(const std::exception& e) { fprintf(stderr, "Graphics card not usable (%s), using the processor.\n", e.what()); }
		gpu.reset();
		Card::last().reset(); // it may keep the error
		return false;
	}
	void to_card() {
		on_card([&] {
			if(!gpu) {
				const auto card = Card::find();
				if(!card) return;
				auto c = std::make_unique<Gpu>(card);
				c->send_grid(g, h);
				c->send_bodies(body, first, list, corner, levels[0], h);
				c->room();
				gpu = std::move(c);
			} else { gpu->send_fill(g); gpu->send_bodies(body, first, list, corner, levels[0], h); }
			vector<float>().swap(levels[0].val); // large, and only the card needs it
		});
	}

	void solve_cpu(const vector<double>& rhs, vector<double>& out, int& steps, double& error, double wanted, int most) {
		const size_t n = 3*(size_t)g.nodes;
		vector<double> u(n, 0.0), b(n, 0.0), p(n, 0.0), q(n);
		x.resize(n); r.resize(n); d.resize(n); t.resize(n);
		for(size_t f=0; f<g.moving.size(); f++) for(int c=0; c<3; c++) { b[3*(size_t)g.moving[f]+c] = rhs[3*f+c]; u[3*(size_t)g.moving[f]+c] = out[3*f+c]; }
		auto dot = [&](const vector<double>& v, const auto& w) { double s = 0;
			#pragma omp parallel for reduction(+:s)
			for(size_t i=0; i<n; i++) s += v[i]*w[i];
			return s; };
		const double all = std::sqrt(dot(b, b));
		multiply(g, g.K, u.data(), q.data());
		#pragma omp parallel for
		for(size_t i=0; i<n; i++) b[i] -= q[i];
		double rz=0, rr=std::sqrt(dot(b, b));
		steps = 0;
		error = all>0 ? rr/all : 0;
		while(error>wanted&&steps<most) {
			report(false, error);
			const float scale = (float)(1/rr);
			#pragma omp parallel for
			for(size_t i=0; i<n; i++) r[i] = (float)(b[i]*(double)scale);
			help();
			const double now=dot(b, x)*rr, beta=steps ? now/rz : 0;
			rz = now;
			#pragma omp parallel for
			for(size_t i=0; i<n; i++) p[i] = rr*x[i]+beta*p[i];
			multiply(g, g.K, p.data(), q.data());
			const double pq=dot(p, q), a=rz/pq;
			if(!(pq>0)||!(rz>0)) break; // the helper isn't good for this one
			#pragma omp parallel for
			for(size_t i=0; i<n; i++) { u[i] += a*p[i]; b[i] -= a*q[i]; }
			rr = std::sqrt(dot(b, b));
			error = rr/all;
			steps++;
		}
		for(size_t f=0; f<g.moving.size(); f++) for(int c=0; c<3; c++) out[3*f+c] = u[3*(size_t)g.moving[f]+c];
	}
};

struct Threads { // one per core, for as long as this exists. Two per core are slower, and much slower if other programs run as well
	const int before = omp_get_max_threads();
	Threads() { omp_set_num_threads(std::min(before, std::max(1, omp_get_num_procs()/2))); }
	~Threads() { omp_set_num_threads(before); }
};
Multigrid::Multigrid() : impl_(new Impl) {}
Multigrid::~Multigrid() {}
void Multigrid::clear() { impl_ = std::make_unique<Impl>(); }
bool Multigrid::ready() const { return impl_->ready; }
bool Multigrid::on_gpu() const { return (bool)impl_->gpu; }
std::string Multigrid::device() const { return on_gpu() ? impl_->gpu->card->name : "processor"; }
void Multigrid::prepare(const Blocks& blocks, bool gpu) {
	const Threads threads;
	clear();
	Impl& s = *impl_;
	s.watch = &watch;
	s.make_grid(blocks);
	s.coarse_levels();
	if(gpu) s.to_card();
	s.ready = true;
}
void Multigrid::refill(const float* fill) { // the helper is made again as well: it takes less time than the steps that an old one would cost
	const Threads threads;
	Impl& s = *impl_;
	s.set_fill(fill);
	s.coarse_levels();
	if(s.gpu) s.to_card();
}
void Multigrid::solve(const vector<double>& rhs, vector<double>& x, int& iterations, double& error, double wanted, int most) {
	const Threads threads;
	Impl& s = *impl_;
	iterations = 0;
	error = 0;
	if(x.size()!=rhs.size()||std::all_of(rhs.begin(), rhs.end(), [](double v) { return v==0; })) x.assign(rhs.size(), 0.0);
	for(int turn=0; turn<4; turn++) { // the solver only updates its error. Another turn measures the true one, and goes on if it is larger
		int steps = 0;
		const int before = iterations;
		if(s.gpu&&!s.on_card([&] { s.solve_gpu(rhs, x, steps, error, wanted, most-before); })) s.coarse_levels();
		if(!s.gpu) s.solve_cpu(rhs, x, steps, error, wanted, most-before);
		iterations += steps;
		if(steps==0||iterations>=most||wanted>1e-3||error>wanted) break;
	}
}
void Multigrid::product(const vector<float>& x, vector<float>& y) const {
	const Threads threads;
	const Grid& g = impl_->g;
	vector<double> u(3*(size_t)g.nodes, 0.0), v(u.size());
	#pragma omp parallel for
	for(size_t f=0; f<g.moving.size(); f++) for(int c=0; c<3; c++) u[3*(size_t)g.moving[f]+c] = x[3*f+c];
	multiply(g, g.K, u.data(), v.data());
	y.resize(x.size());
	#pragma omp parallel for
	for(size_t f=0; f<g.moving.size(); f++) for(int c=0; c<3; c++) y[3*f+c] = (float)v[3*(size_t)g.moving[f]+c];
}
size_t Multigrid::bytes() const {
	const Impl& s = *impl_;
	if(s.gpu) return s.gpu->bytes;
	size_t b = 0;
	auto add = [&](const auto& v) { b += v.capacity()*sizeof(v[0]); };
	add(s.g.edge); add(s.g.type); add(s.g.fill); add(s.g.D); add(s.g.own); add(s.g.K); add(s.g.Kf); add(s.g.place); add(s.body); add(s.list); add(s.first); add(s.corner);
	for(const Level& l : s.levels) { add(l.val); add(l.col); add(l.D); add(l.factor); }
	return b+s.g.nodes*3*(4*8+4*4);
}
