#include "analysis.hpp"
#include "peaks.hpp"
#include "pocket.hpp"
#include <cstdarg>
#include "voxelizer.hpp"
#include <algorithm>
#include <random>
#include <array>
#include <chrono>
#include <cmath>
#include <map>
#include <cstring>
#include <stdexcept>

using std::string;
using std::vector;

// Printed plastics: Bambu Lab technical data sheets, ISO 527, specimens printed with 100 % infill, X-Y and Z direction.
// Where two versions of a sheet differ, the lower values. Metals: usual yield strength.
const Material materials[] = {
	{ "PLA",                     2580, 2060, 35, 31, 0.122f, 0.075f, 1.24f, true },
	{ "PLA Tough",               2330, 2110, 36, 31, 0.082f, 0.056f, 1.26f, true },
	{ "PLA-CF",                  2790, 2160, 38, 26, 0.127f, 0.036f, 1.22f, true },
	{ "PETG",                    1460, 1120, 48, 39, 0.112f, 0.057f, 1.25f, true },
	{ "PETG-CF",                 2460, 1340, 59, 38, 0.104f, 0.047f, 1.25f, true },
	{ "ASA",                     2450, 2120, 37, 31, 0.092f, 0.046f, 1.05f, true },
	{ "PC (polycarbonate)",      2110, 1450, 55, 34, 0.038f, 0.021f, 1.20f, true },
	{ "PAHT-CF (nylon, dry)",    3860, 2180, 88, 64, 0.104f, 0.052f, 1.06f, true },
	{ "TPU 95A (rubbery)",        9.2f, 7.8f, 29.6f, 23.2f, 7.0f, 5.0f, 1.20f, true },
	{ "PLA (CNC Kitchen)",       3300, 2700, 62, 31, 0.122f, 0.075f, 1.24f, true },
	{ "PETG (CNC Kitchen)",      1900, 1460, 55, 36, 0.112f, 0.057f, 1.27f, true },
	{ "PLA (Prusament)",         2300, 1900, 51, 17, 0.122f, 0.075f, 1.24f, true },
	{ "PETG (Prusament)",        1500, 1150, 47, 18, 0.112f, 0.057f, 1.27f, true },
	{ "ASA (Prusament)",         1600, 1400, 42, 11, 0.092f, 0.046f, 1.07f, true },
	{ "Aluminium 6061-T6",      69000, 69000, 240, 240, 0.10f, 0.10f, 2.70f, false },
	{ "Steel S235",            210000, 210000, 235, 235, 0.26f, 0.26f, 7.85f, false },
};
const int material_count = sizeof(materials)/sizeof(materials[0]);
const char* const material_groups[] = { "3D printed (Bambu Lab data sheets)", "3D printed (bars tested by CNC Kitchen)", "3D printed (Prusa data sheets)", "Solid metal" };
int group_of(int i) { return !materials[i].printed ? 3 : strstr(materials[i].name, "CNC Kitchen") ? 1 : strstr(materials[i].name, "Prusament") ? 2 : 0; }
float weak_layers(const Material& m) { // the worst tenth of 54 PLA and 27 PETG filaments (filamentdb.app); ABS as measured by CNC Kitchen and ASA by Prusa, both printed without a warm chamber
	const std::string n = m.name;
	const float f = n.rfind("PLA", 0)==0 ? 16 : n.rfind("PETG", 0)==0 ? 20 : n.rfind("ASA", 0)==0 ? 11 : n.rfind("ABS", 0)==0 ? 14 : 0.5f*m.strength_z;
	return std::min(f, 0.8f*m.strength_z);
}
const Detail details[detail_count] = {
	{ "Fast",     90000,  "About 30,000 cells. For trying things out." },
	{ "Balanced", 330000, "About 100,000 cells." },
	{ "Fine",     800000, "About 250,000 cells. For thin walls and the final check." },
	{ "Finest",   3300000, "About 1 million cells. Takes up to a minute or two and several GB of memory. For infill: is it enough?" },
};
const char* const place_names[PLACE_COUNT] = { "walls", "top, bottom and full areas", "infill", "infill where it meets the walls" };
static const float poisson = 0.35f;
static const float infill_power = 1.5f; // stiffness and strength of infill = density^1.5, a rough rule between sparse foam (2) and walls along the force (1)
static const double tear_reach = 0.8; // mm. Strength x stretch x this is the energy that tears the plastic: 4.9 kJ/m2 for PETG along the layers and 1.6 between them (measured: 4.0, and 1.1 to 1.3)
static const float shear_share = 0.6f;  // shear strength of the bond between layers, as a share of its tensile strength

Vec3 Force::direction() const {
	const float d = 3.14159265f/180;
	return {cosf(tilt*d)*cosf(turn*d), cosf(tilt*d)*sinf(turn*d), sinf(tilt*d)};
}
void Force::aim(Vec3 d) {
	const float l = length(d);
	if(!(l>0)) return;
	d = (1/l)*d;
	tilt = asinf(std::clamp(d.z, -1.0f, 1.0f))*57.29578f;
	if(hypotf(d.x, d.y)>1e-4f) turn = atan2f(d.y, d.x)*57.29578f;
}

static const int cx[8]={0,1,0,1,0,1,0,1}, cy[8]={0,0,1,1,0,0,1,1}, cz[8]={0,0,0,0,1,1,1,1};

struct Element { // one cell of solid material
	double C[6][6]; // strain (xx yy zz xy yz xz) -> stress
	double K[24][24];
	double corner[8][6][24]; // movement of the 8 nodes -> strain at every corner
	static void strain(const double h[3], double x, double y, double z, double B[6][24]) { // x y z: 0..1 inside of the cell
		memset(B, 0, sizeof(double)*6*24);
		for(int a=0; a<8; a++) {
			const double X=cx[a] ? x : 1-x, Y=cy[a] ? y : 1-y, Z=cz[a] ? z : 1-z;
			const double dx=(cx[a] ? 1 : -1)*Y*Z/h[0], dy=(cy[a] ? 1 : -1)*X*Z/h[1], dz=(cz[a] ? 1 : -1)*X*Y/h[2];
			const int j = 3*a;
			B[0][j]=dx; B[1][j+1]=dy; B[2][j+2]=dz;
			B[3][j]=dy; B[3][j+1]=dx;
			B[4][j+1]=dz; B[4][j+2]=dy;
			B[5][j]=dz; B[5][j+2]=dx;
		}
	}
	double M[9][24], size[3]; // movement of the nodes -> bulges
	static void slopes(const double h[3], double x, double y, double z, double G[6][9]) { // of the bulges
		memset(G, 0, sizeof(double)*6*9);
		const double d[3] = {4*(1-2*x)/h[0], 4*(1-2*y)/h[1], 4*(1-2*z)/h[2]}; // slope of 4 x (1-x)
		for(int a=0; a<3; a++) {
			const int j = 3*a;
			if(a==0) { G[0][j]=d[0]; G[3][j+1]=d[0]; G[5][j+2]=d[0]; }
			if(a==1) { G[3][j]=d[1]; G[1][j+1]=d[1]; G[4][j+2]=d[1]; }
			if(a==2) { G[5][j]=d[2]; G[4][j+1]=d[2]; G[2][j+2]=d[2]; }
		}
	}
	void at(double x, double y, double z, double B[6][24]) const { // movement -> stretch at any place of the cell
		double G[6][9];
		strain(size, x, y, z, B);
		slopes(size, x, y, z, G);
		for(int i=0; i<6; i++) for(int k=0; k<9; k++) if(G[i][k]!=0) for(int j=0; j<24; j++) B[i][j] -= G[i][k]*M[k][j];
	}
	struct Stuff { double E, Ez, G, Gz, thin, thin_z; }; // stiffness along and across the layers, shear; thin: stretch sideways per stress, within the layers and across them
	static Stuff solid(const Material& m) { const double v=poisson; return {m.stiffness, m.stiffness_z, 0.5*m.stiffness/(1+v), 0.5*m.stiffness_z/(1+v), v/m.stiffness, v/m.stiffness}; }
	static void directions(Vec3 layers, double degrees, double q[3][3]) { // x y along the layers, z across them
		const Vec3 z=layers, a=std::fabs(z.x)<0.8f ? Vec3{1, 0, 0} : Vec3{0, 1, 0}, u=cross(a, z), y0=(-1/length(u))*u, x0=cross(y0, z); // x0: "a", as far as it lies within the layers
		const float c=(float)std::cos(degrees*M_PI/180), s=(float)std::sin(degrees*M_PI/180);
		const Vec3 x=c*x0+s*y0, y=c*y0-s*x0;
		const Vec3 all[3] = {x, y, z};
		for(int i=0; i<3; i++) { q[i][0]=all[i].x; q[i][1]=all[i].y; q[i][2]=all[i].z; }
	}
	Element(const Material& m, Vec3 layers, const double h[3]) : Element(solid(m), layers, 0, h) {}
	Element(const Stuff& m, Vec3 layers, double degrees, const double h[3]) {
		const int axis = 2; // first with the layers along z, then turned
		double S[3][3]; // stretch per stress along x y z
		for(int i=0; i<3; i++) for(int j=0; j<3; j++) S[i][j] = i==j ? 1/(i==axis ? m.Ez : m.E) : i==axis||j==axis ? -m.thin_z : -m.thin;
		const double det = S[0][0]*(S[1][1]*S[2][2]-S[1][2]*S[2][1])-S[0][1]*(S[1][0]*S[2][2]-S[1][2]*S[2][0])+S[0][2]*(S[1][0]*S[2][1]-S[1][1]*S[2][0]);
		memset(C, 0, sizeof(C));
		for(int i=0; i<3; i++) for(int j=0; j<3; j++) {
			const int a=(j+1)%3, b=(j+2)%3, c=(i+1)%3, d=(i+2)%3;
			C[i][j] = (S[a][c]*S[b][d]-S[a][d]*S[b][c])/det;
		}
		const int pair[3][2] = {{0, 1}, {1, 2}, {0, 2}};
		for(int i=0; i<3; i++) C[3+i][3+i] = pair[i][0]==axis||pair[i][1]==axis ? m.Gz : m.G;
		{ // C = T' C T, T: strain -> strain along the layers
			double q[3][3];
			directions(layers, degrees, q);
			double T[6][6], half[6][6];
			for(int i=0; i<6; i++) for(int j=0; j<6; j++) {
				const int a=i<3 ? i : pair[i-3][0], b=i<3 ? i : pair[i-3][1], c=j<3 ? j : pair[j-3][0], d=j<3 ? j : pair[j-3][1];
				T[i][j] = j<3 ? q[a][c]*q[b][c] : 0.5*(q[a][c]*q[b][d]+q[a][d]*q[b][c]);
				if(i>=3) T[i][j] *= 2;
			}
			for(int i=0; i<6; i++) for(int j=0; j<6; j++) { half[i][j] = 0; for(int k=0; k<6; k++) half[i][j] += C[i][k]*T[k][j]; }
			for(int i=0; i<6; i++) for(int j=0; j<6; j++) { C[i][j] = 0; for(int k=0; k<6; k++) C[i][j] += T[k][i]*half[k][j]; }
		}
		memset(K, 0, sizeof(K));
		const double g = 0.5/std::sqrt(3.0);
		for(int q=0; q<8; q++) {
			double B[6][24];
			strain(h, 0.5+(cx[q] ? g : -g), 0.5+(cy[q] ? g : -g), 0.5+(cz[q] ? g : -g), B);
			for(int i=0; i<24; i++) for(int j=0; j<24; j++) for(int a=0; a<6; a++) for(int b=0; b<6; b++) K[i][j] += B[a][i]*C[a][b]*B[b][j]*h[0]*h[1]*h[2]/8;
		}
		// A block can't bend by itself, so thin walls get far too stiff. Nine more movements, one bulge per direction, repair that
		// (Wilson, Taylor). They live inside of the cell, so they can be solved right here.
		auto bulge = [&](double x, double y, double z, double G[6][9]) { slopes(h, x, y, z, G); };
		double A[9][9+24] = {}; // inner stiffness | coupling with the nodes
		for(int q=0; q<8; q++) {
			const double x=0.5+(cx[q] ? g : -g), y=0.5+(cy[q] ? g : -g), z=0.5+(cz[q] ? g : -g);
			double B[6][24], G[6][9];
			strain(h, x, y, z, B);
			bulge(x, y, z, G);
			for(int i=0; i<9; i++) for(int a=0; a<6; a++) for(int b=0; b<6; b++) {
				const double w = G[a][i]*C[a][b]*h[0]*h[1]*h[2]/8;
				if(w==0) continue;
				for(int j=0; j<9; j++) A[i][j] += w*G[b][j];
				for(int j=0; j<24; j++) A[i][9+j] += w*B[b][j];
			}
		}
		double L[9][24];
		for(int i=0; i<9; i++) for(int j=0; j<24; j++) L[i][j] = A[i][9+j];
		for(int i=0; i<9; i++) { // the matrix is positive definite: no pivoting
			const double p = 1/A[i][i];
			for(int j=i; j<33; j++) A[i][j] *= p;
			for(int k=0; k<9; k++) if(k!=i&&A[k][i]!=0) { const double f = A[k][i]; for(int j=i; j<33; j++) A[k][j] -= f*A[i][j]; }
		}
		for(int i=0; i<24; i++) for(int j=0; j<24; j++) for(int k=0; k<9; k++) K[i][j] -= L[k][i]*A[k][9+j];
		for(int i=0; i<9; i++) for(int j=0; j<24; j++) M[i][j] = A[i][9+j];
		for(int a=0; a<3; a++) size[a] = h[a];
		for(int q=0; q<8; q++) at(cx[q], cy[q], cz[q], corner[q]);
	}
};

__attribute__((format(printf, 1, 2))) static string text(const char* format, ...) { // the compiler checks the arguments
	char b[256];
	va_list a;
	va_start(a, format);
	vsnprintf(b, sizeof(b), format, a);
	va_end(a);
	return b;
}

// How much of the strength this stress uses up. Bulk plastic: von Mises. Between layers: pulled apart or sheared.
static void usage_of(const double s[6], const Material& m, Vec3 n, double& bulk, double& bond) { // n: across the layers
	const double a=s[0]-s[1], b=s[1]-s[2], c=s[2]-s[0];
	bulk = std::sqrt(0.5*(a*a+b*b+c*c)+3*(s[3]*s[3]+s[4]*s[4]+s[5]*s[5]))/m.strength;
	bond = 0;
	if(!m.printed) return;
	const double x=s[0]*n.x+s[3]*n.y+s[5]*n.z, y=s[3]*n.x+s[1]*n.y+s[4]*n.z, z=s[5]*n.x+s[4]*n.y+s[2]*n.z; // on the plane between two layers
	const double out = x*n.x+y*n.y+z*n.z;
	const double pull = std::max(out, 0.0)/m.strength_z;
	const double shear = std::sqrt(std::max(x*x+y*y+z*z-out*out, 0.0))/(shear_share*m.strength_z);
	bond = std::sqrt(pull*pull+shear*shear);
}

// Material curve: x is the stretch compared with the one a springy material has at full strength, "end" where it breaks.
struct Curve {
	double end, top, straight;
	Curve(double stiffness, double strength, double stretch) {
		end = std::max(stiffness*stretch/strength, 1.0);
		top = std::min(end, 1.4); // full strength from here on
		straight = 2-top;
	}
	double operator()(double x) const {
		if(x<=straight) return x;
		if(x>=top) return 1;
		return 1-(top-x)*(top-x)/(2*(top-straight));
	}
};
float stress_at(const Material& m, bool z, float stretch) {
	const double E=z ? m.stiffness_z : m.stiffness, S=z ? m.strength_z : m.strength, x=stretch*E/S;
	const Curve c(E, S, z ? m.stretch_z : m.stretch);
	return x>c.end*1.0001 ? 0 : (float)(S*c(x));
}

bool Result::inside(Vec3 p) const {
	if(frame.turned) p = frame.turn.back()*(p-frame.shift);
	const int i=(int)std::floor(p.x/cell.x+0.5f*n[0]), j=(int)std::floor(p.y/cell.y+0.5f*n[1]), k=(int)std::floor(p.z/cell.z+0.5f*n[2]);
	return i>=0&&j>=0&&k>=0&&i<n[0]&&j<n[1]&&k<n[2]&&solid[i+(size_t)n[0]*(j+(size_t)n[1]*k)];
}
bool Result::at(Vec3 p, Vec3& m, float& u) const {
	if(frame.turned) p = frame.turn.back()*(p-frame.shift);
	const float x=std::clamp(p.x/cell.x+0.5f*n[0], 0.0f, (float)n[0]), y=std::clamp(p.y/cell.y+0.5f*n[1], 0.0f, (float)n[1]), z=std::clamp(p.z/cell.z+0.5f*n[2], 0.0f, (float)n[2]);
	const int i=std::min((int)x, n[0]-1), j=std::min((int)y, n[1]-1), k=std::min((int)z, n[2]-1);
	float total = 0;
	m = {};
	u = 0;
	auto add = [&](int a, int b, int c, float w) {
		const size_t q = index(a, b, c);
		if(!used[q]||!(w>0)) return;
		m = m+w*move[q];
		u += w*usage[q];
		total += w;
	};
	for(int c=0; c<8; c++) add(i+cx[c], j+cy[c], k+cz[c], (cx[c] ? x-i : 1-x+i)*(cy[c] ? y-j : 1-y+j)*(cz[c] ? z-k : 1-z+k)+1e-5f);
	for(int r=1; r<=2&&total<1e-3f; r++) { // surface that lies a bit outside of the cells
		for(int c=-r; c<=r+1; c++) for(int b=-r; b<=r+1; b++) for(int a=-r; a<=r+1; a++) {
			const int I=i+a, J=j+b, K=k+c;
			if(I<0||J<0||K<0||I>n[0]||J>n[1]||K>n[2]) continue;
			const float d = (I-x)*(I-x)+(J-y)*(J-y)+(K-z)*(K-z);
			add(I, J, K, 1/(d*d+0.01f));
		}
	}
	if(!(total>0)) return false;
	m = (1/total)*m;
	u /= total;
	m = frame.direction(m);
	return true;
}

struct Analysis::Cut { // only a smaller box inside of the cell has material: that box, moved by the corners of the cell
	double K[24][24]={}, corner[8][6][24]={}, middle[6][24]={}; // movement of the cell -> stretch at the corners and in the middle of the box
	double volume; // compared with the cell
	double from[3], to[3]; // the box, 0..1 in the cell for most, slivers of the next cell can be added
	Cut(const Element::Stuff& m, Vec3 layers, double degrees, const double h[3], const double lo[3], const double hi[3]) {
		const double size[3] = {h[0]*(hi[0]-lo[0]), h[1]*(hi[1]-lo[1]), h[2]*(hi[2]-lo[2])};
		volume = (hi[0]-lo[0])*(hi[1]-lo[1])*(hi[2]-lo[2]);
		for(int a=0; a<3; a++) { from[a] = lo[a]; to[a] = hi[a]; }
		const Element box(m, layers, degrees, size);
		double T[8][8], half[24][24]={}, mid[6][24];
		for(int a=0; a<8; a++) for(int b=0; b<8; b++) {
			const double x=cx[a] ? hi[0] : lo[0], y=cy[a] ? hi[1] : lo[1], z=cz[a] ? hi[2] : lo[2];
			T[a][b] = (cx[b] ? x : 1-x)*(cy[b] ? y : 1-y)*(cz[b] ? z : 1-z);
		}
		auto onto = [&](const double* from, double* to) { for(int b=0; b<8; b++) for(int g=0; g<3; g++) { double t = 0; for(int a=0; a<8; a++) t += from[3*a+g]*T[a][b]; to[3*b+g] = t; } };
		for(int i=0; i<24; i++) onto(box.K[i], half[i]);
		for(int j=0; j<24; j++) {
			double column[24], out[24];
			for(int i=0; i<24; i++) column[i] = half[i][j];
			onto(column, out);
			for(int i=0; i<24; i++) K[i][j] = out[i];
		}
		for(int q=0; q<8; q++) for(int i=0; i<6; i++) onto(box.corner[q][i], corner[q][i]);
		box.at(0.5, 0.5, 0.5, mid);
		for(int i=0; i<6; i++) onto(mid[i], middle[i]);
	}
};
struct Analysis::Infill { // evenly spread infill, with the stiffness and strength of its pattern
	InfillRule rule;
	std::unique_ptr<Element> cell;
	vector<std::shared_ptr<const Cut>> cuts; // the same boxes as in cuts_
	double q[3][3];                          // its directions
	void usage(const double s[6], const Material& m, double& bulk, double& bond) const { // s: average stress in it
		double t[3][3], w[3][3];
		const double a[3][3] = {{s[0], s[3], s[5]}, {s[3], s[1], s[4]}, {s[5], s[4], s[2]}};
		for(int i=0; i<3; i++) for(int j=0; j<3; j++) { t[i][j] = 0; for(int k=0; k<3; k++) t[i][j] += q[i][k]*a[k][j]; }
		for(int i=0; i<3; i++) for(int j=0; j<3; j++) { w[i][j] = 0; for(int k=0; k<3; k++) w[i][j] += t[i][k]*q[j][k]; }
		const double x=w[0][0]/rule.S, y=w[1][1]/rule.S, z=w[2][2]/rule.Sz, xy=w[0][1]/rule.T, across=std::sqrt(w[0][2]*w[0][2]+w[1][2]*w[1][2])/rule.Tz;
		bulk = std::sqrt(x*x+y*y+z*z+xy*xy+across*across)/m.strength;
		const double pull=std::max(z, 0.0)/m.strength_z, shear=across/(std::sqrt(3.0)*shear_share*m.strength_z);
		bond = std::sqrt(pull*pull+shear*shear);
	}
};
struct Analysis::Pockets {
	static const int fine = 4; // looks at every cell in 4 x 4 x 4 pieces
	struct Cell { PocketMath::Moments m; float at[8][3], middle[3]; }; // at: the outermost plastic towards every corner
	std::unique_ptr<PocketMath> math;
	vector<int32_t> number;    // of every cell; -1: solid, -2: empty
	vector<Cell> cells;
	vector<uint8_t> kind;      // per grid cell
	vector<std::array<float, 3>> share; // walls, skin, infill in every cell with plastic
	vector<int32_t> found;     // per grid cell: index in share, -1: none
	vector<float> middle;      // 6 x 24 per cell: movement -> stretch in the middle of the plastic
	double plastic=0, whole=0; // mm^3; whole: without what is printed twice where lines cross
};
static Vec3 across_layers(const Part& p) { const float l = length(p.layers); return l>1e-6f ? (1/l)*p.layers : Vec3{0, 0, 1}; }

void Analysis::prepare_infill(const Part& part, Pattern pattern, float density) {
	infill_ = std::make_shared<Infill>();
	Infill& f = *infill_;
	const InfillRule& r = f.rule = infill_rule(pattern, density);
	double degrees = 45; // slicers draw the lines at 45 degrees to the printer
	if(part.printed) { // as they were drawn, for lines that cross at right angles
		double c=0, s=0;
		for(const Bead& b : part.printed->beads) if(b.kind==Bead::SPARSE) { const double x=b.b.x-b.a.x, y=b.b.y-b.a.y, a=4*std::atan2(y, x), l=std::hypot(x, y); c += l*std::cos(a); s += l*std::sin(a); }
		if(c!=0||s!=0) degrees = std::atan2(s, c)/4*180/M_PI;
	}
	const double E=part.material.stiffness, k=part.material.stiffness_z/E; // k: layers don't hold together as stiffly
	const Element::Stuff stuff = {E*r.E, E*r.Ez*k, E*r.G, E*r.Gz*k, r.nu/(E*r.E), r.nuz/(E*r.Ez)};
	const double H[3]={base_.cell.x, base_.cell.y, base_.cell.z};
	const Vec3 layers = across_layers(part);
	Element::directions(layers, degrees, f.q);
	f.cell = std::make_unique<Element>(stuff, layers, degrees, H);
	for(const auto& c : cuts_) f.cuts.push_back(std::make_shared<Cut>(stuff, layers, degrees, H, c->from, c->to));
	sparse_.assign(base_.solid.size(), 0);
}
void Analysis::equations(Matrix& m, const Part& part, const vector<float>& soft) const {
	const int* const n = base_.n;
	const int free = (int)where_.size();
	const size_t sy=n[0], sz=(size_t)n[0]*n[1];
	const double H[3]={base_.cell.x, base_.cell.y, base_.cell.z};
	const Element e(part.material, across_layers(part), H);
	m.ptr.assign(3*(size_t)free+1, 0);
	m.coords.resize(3*(size_t)free);
	const int nx=n[0]+1, ny=n[1]+1;
	auto row = [&](size_t f, double block[27][3][3], int neighbor[27]) { // the 27 nodes around this one
		const size_t q = where_[f];
		const int i=(int)(q%nx), j=(int)(q/nx%ny), k=(int)(q/((size_t)nx*ny));
		for(int b=0; b<27; b++) neighbor[b] = -1;
		if(block) memset(block, 0, sizeof(double)*27*9);
		for(int t=0; t<8; t++) {
			const int x=i-cx[t], y=j-cy[t], z=k-cz[t];
			if(x<0||y<0||z<0||x>=n[0]||y>=n[1]||z>=n[2]) continue;
			const size_t c = x+y*sy+z*sz;
			if(!base_.solid[c]) continue;
			const double softer = soft.empty() ? 1 : soft[c];
			if(pockets_&&pockets_->number[c]>=0) {
				double K[300], M[9][24], mean[6][9];
				pockets_->math->solve(pockets_->cells[pockets_->number[c]].m, K, M, mean);
				for(int s=0; s<8; s++) {
					const int32_t o = number_[base_.index(x+cx[s], y+cy[s], z+cz[s])];
					if(o<0) continue;
					const int b = (cx[s]-cx[t]+1)+3*(cy[s]-cy[t]+1)+9*(cz[s]-cz[t]+1);
					neighbor[b] = o;
					if(block) for(int r=0; r<3; r++) for(int g=0; g<3; g++) block[b][r][g] += softer*K[PocketMath::packed(3*t+r, 3*s+g)];
				}
				continue;
			}
			const auto& K = cut_[c]>=0 ? cuts_[cut_[c]]->K : e.K;
			const double full=softer*fill_[c], sparse=infill_ ? softer*sparse_[c] : 0;
			const auto& L = !infill_ ? K : cut_[c]>=0 ? infill_->cuts[cut_[c]]->K : infill_->cell->K;
			for(int s=0; s<8; s++) {
				const int32_t o = number_[base_.index(x+cx[s], y+cy[s], z+cz[s])];
				if(o<0) continue;
				const int b = (cx[s]-cx[t]+1)+3*(cy[s]-cy[t]+1)+9*(cz[s]-cz[t]+1);
				neighbor[b] = o;
				if(block) for(int r=0; r<3; r++) for(int g=0; g<3; g++) block[b][r][g] += full*K[3*t+r][3*s+g]+sparse*L[3*t+r][3*s+g];
			}
		}
	};
	#pragma omp parallel for schedule(static, 1024)
	for(int f=0; f<free; f++) {
		int neighbor[27], count=0;
		row(f, nullptr, neighbor);
		for(int b=0; b<27; b++) count += neighbor[b]>=0;
		for(int r=0; r<3; r++) m.ptr[3*(size_t)f+r+1] = 3*count;
	}
	for(size_t i=0; i<3*(size_t)free; i++) m.ptr[i+1] += m.ptr[i];
	m.col.resize(m.ptr.back());
	m.val.resize(m.ptr.back());
	vector<int32_t> spring_at(springs_.empty() ? 0 : free, -1);
	for(size_t i=0; i<springs_.size(); i++) spring_at[springs_[i].node] = (int32_t)i;
	#pragma omp parallel for schedule(static, 1024)
	for(int f=0; f<free; f++) {
		int neighbor[27];
		double block[27][3][3];
		row(f, block, neighbor);
		for(int r=0; r<3; r++) {
			size_t at = m.ptr[3*(size_t)f+r];
			for(int b=0; b<27; b++) if(neighbor[b]>=0) for(int g=0; g<3; g++) { m.col[at] = 3*(ptrdiff_t)neighbor[b]+g; m.val[at++] = block[b][r][g]; }
		}
		if(!springs_.empty()&&spring_at[f]>=0) { // the block of the node itself
			static const int which[3][3] = {{0, 3, 5}, {3, 1, 4}, {5, 4, 2}};
			int before = 0;
			for(int b=0; b<13; b++) before += neighbor[b]>=0;
			for(int r=0; r<3; r++) for(int g=0; g<3; g++) m.val[m.ptr[3*(size_t)f+r]+3*before+g] += springs_[spring_at[f]].k[which[r][g]];
		}
		const size_t q = where_[f];
		const Vec3 p = base_.node((int)(q%nx), (int)(q/nx%ny), (int)(q/((size_t)nx*ny)));
		m.coords[3*(size_t)f]=p.x; m.coords[3*(size_t)f+1]=p.y; m.coords[3*(size_t)f+2]=p.z;
	}
}

void Analysis::give_to_solver(const Part& part) {
	const double H[3]={base_.cell.x, base_.cell.y, base_.cell.z};
	const Element e(part.material, across_layers(part), H);
	const size_t cells=base_.solid.size(), cuts=cuts_.size();
	Blocks b;
	for(int a=0; a<3; a++) { b.n[a] = base_.n[a]; b.cell[a] = H[a]; }
	b.whole = e.K[0];
	for(const auto& c : cuts_) b.cuts.push_back(c->K[0]);
	if(infill_) { // even infill is just another material
		b.cuts.push_back(infill_->cell->K[0]);
		for(const auto& c : infill_->cuts) b.cuts.push_back(c->K[0]);
	}
	vector<int32_t> kind = cut_;
	factor_.assign(cells, 1);
	const auto mixed = [&](size_t c) { return infill_&&sparse_[c]>0&&fill_[c]>0; };
	for(size_t c=0; c<cells; c++) if(base_.solid[c]) {
		if((pockets_&&pockets_->number[c]>=0)||mixed(c)) continue;
		const bool sparse = infill_&&sparse_[c]>0;
		factor_[c] = sparse ? sparse_[c] : fill_[c];
		if(sparse) kind[c] = (int32_t)cuts+1+cut_[c];
	}
	b.own = [&](size_t c, double K[24][24]) {
		if(pockets_&&pockets_->number[c]>=0) {
			double half[300], M[9][24], mean[6][9];
			pockets_->math->solve(pockets_->cells[pockets_->number[c]].m, half, M, mean);
			for(int i=0; i<24; i++) for(int j=0; j<24; j++) K[i][j] = half[PocketMath::packed(i, j)];
			return true;
		}
		if(!mixed(c)) return false;
		const auto &p=cut_[c]>=0 ? cuts_[cut_[c]]->K : e.K, &q=cut_[c]>=0 ? infill_->cuts[cut_[c]]->K : infill_->cell->K;
		for(int i=0; i<24; i++) for(int j=0; j<24; j++) K[i][j] = fill_[c]*p[i][j]+sparse_[c]*q[i][j];
		return true;
	};
	soft_.clear();
	b.solid=base_.solid.data(); b.fill=softened(); b.cut=kind.data(); b.number=number_.data(); b.free=where_.size(); b.springs=springs_;
	solver_.set_blocks(b, part.gpu, [this, part](Matrix& m, const float*) { equations(m, part, soft_); });
}
const float* Analysis::softened() {
	softened_ = factor_;
	if(!soft_.empty()) for(size_t c=0; c<softened_.size(); c++) softened_[c] *= soft_[c];
	return softened_.data();
}

// How full every cell really is. Returns the volume of the plastic in mm^3.
double Analysis::fill_from_lines(const Part& part, const TriMesh& mesh) {
	const GCode& g = *part.printed;
	const float mm = part.mm;
	const int* const n = base_.n;
	const size_t sy=n[0], sz=(size_t)n[0]*n[1];
	const float scale = mm/mesh.source_size, H[3]={base_.cell.x, base_.cell.y, base_.cell.z};
	const float cell_volume=H[0]*H[1]*H[2], fine=std::min({H[0], H[1], H[2]})/2.5f;
	vector<float> share(base_.solid.size(), 0), sparse(base_.solid.size(), 0); // walls and full areas; infill
	double volume = 0;
	#pragma omp parallel for schedule(dynamic, 256) reduction(+:volume)
	for(size_t i=0; i<g.beads.size(); i++) {
		const Bead& b = g.beads[i];
		const Vec3 p=scale*(b.a-mesh.source_center), d=scale*(b.b-b.a);
		const float l=length(d), w=scale*b.width, h=scale*b.height;
		if(!(l>0)||!(w>0)||!(h>0)) continue;
		const float area = std::max(w-0.2146f*h, 0.5f*w)*h; // round sides
		volume += (double)l*area;
		const Vec3 side = {-d.y/l, d.x/l, 0};
		const float spread = area/h; // the lines touch where the slicer put them side by side
		const int nw=std::clamp((int)std::ceil(spread/fine), 1, 100), nl=std::clamp((int)std::ceil(l*nw/spread), 1, 1000000);
		const float part = l*area/((float)nl*nw)/cell_volume;
		// small upright boxes, shared exactly between the cells they touch
		auto split = [&](int axis, float middle, float size, int& first, float weight[], int most) {
			const float a=(middle-0.5f*size)/H[axis]+0.5f*n[axis], b=a+size/H[axis];
			first = (int)std::floor(a);
			int count = 0;
			for(; count<most&&first+count<b; count++) weight[count] = (std::min(b, first+count+1.0f)-std::max(a, (float)(first+count)))/(b-a);
			return count;
		};
		for(int a=0; a<nl; a++) for(int c=0; c<nw; c++) {
			const Vec3 q = p+((a+0.5f)/nl)*d+(((c+0.5f)/nw-0.5f)*spread)*side;
			int x, y, z;
			float wx[3], wy[3], wz[64];
			const int cx_=split(0, q.x, spread/nw, x, wx, 3), cy_=split(1, q.y, spread/nw, y, wy, 3), cz_=split(2, q.z, h, z, wz, 64);
			for(int e=0; e<cz_; e++) for(int f=0; f<cy_; f++) for(int o=0; o<cx_; o++) {
				if(x+o<0||y+f<0||z+e<0||x+o>=n[0]||y+f>=n[1]||z+e>=n[2]) continue;
				float& s = (b.kind==Bead::SPARSE ? sparse : share)[x+o+(y+f)*sy+(z+e)*sz];
				#pragma omp atomic
				s += part*wx[o]*wy[f]*wz[e];
			}
		}
	}
	const size_t step[3]={1, sy, sz};
	// The rule for infill only holds for pieces bigger than its pattern: spread the infill over the distance between its lines,
	// but only in the room that the walls and full areas leave.
	vector<float> room(share.size(), 0);
	double all=0, space=0;
	for(size_t c=0; c<share.size(); c++) if(base_.solid[c]) { room[c] = std::max(0.0f, part_[c]-share[c]); if(sparse[c]>0) { all += sparse[c]; space += room[c]; } }
	const float density = g.infill>0.01f ? g.infill : space>0 ? (float)(all/space) : 1; // of all infill
	const int known = find_pattern(g.pattern);
	const Pattern pattern = known>=0 ? (Pattern)known : PATTERN_CUBIC; // about even in all directions
	const float distance = (float)line_distance(pattern, density, scale*g.line);
	for(vector<float>* v : {&sparse, &room}) for(int a=0; a<3; a++) {
		const int reach = (int)std::lround(0.5f*distance/H[a]), o1=(a+1)%3, o2=(a+2)%3;
		if(reach<1) continue;
		#pragma omp parallel for
		for(int i=0; i<n[o1]; i++) for(int j=0; j<n[o2]; j++) {
			vector<double> sum(n[a]+1, 0);
			const size_t start = i*step[o1]+j*step[o2];
			for(int k=0; k<n[a]; k++) sum[k+1] = sum[k]+(*v)[start+k*step[a]];
			for(int k=0; k<n[a]; k++) (*v)[start+k*step[a]] = (float)(sum[std::min(n[a], k+reach+1)]-sum[std::max(0, k-reach)]);
		}
	}
	prepare_infill(part, pattern, density);
	#pragma omp parallel for
	for(int z=0; z<n[2]; z++) for(int y=0; y<n[1]; y++) for(int x=0; x<n[0]; x++) {
		const size_t c = x+y*sy+z*sz;
		if(!base_.solid[c]) continue;
		float s = share[c]/part_[c];
		const int at[3]={x, y, z};
		bool edge = false;
		float around = 0;
		for(int a=0; a<3; a++) for(int k=-1; k<=1; k+=2) {
			const bool in = at[a]+k>=0&&at[a]+k<n[a]&&base_.solid[c+k*(ptrdiff_t)step[a]];
			edge |= !in;
			if(in) around = std::max(around, share[c+k*(ptrdiff_t)step[a]]/part_[c+k*(ptrdiff_t)step[a]]);
		}
		if(edge) s = std::max(s, around); // the surface cuts through this cell, but the block counts as a whole
		s = std::min(s, 1.0f);
		const float infill = room[c]>1e-6f ? std::min(sparse[c]/room[c], 1.0f) : 0;
		sparse_[c] = fill_[c]*(1-s)*std::max(std::pow(infill/density, infill_power), 0.01f); // the rule is for the usual density of this print
		fill_[c] *= s;
	}
	return volume;
}

// Puts the plastic of the printed lines into the cells of the grid.
bool Analysis::fill_pockets(const GCode& g, const TriMesh& mesh, float mm, vector<uint8_t>& mask) {
	const int fine = Pockets::fine, *const n = base_.n, F = fine*fine*fine;
	const size_t sy=n[0], sz=(size_t)n[0]*n[1], cells=sz*n[2];
	const int m[3]={n[0]*fine, n[1]*fine, n[2]*fine};
	const float scale = mm/mesh.source_size, H[3]={base_.cell.x/fine, base_.cell.y/fine, base_.cell.z/fine}; // small cells
	const float smallest = std::min({H[0], H[1], H[2]}), small_volume = H[0]*H[1]*H[2];
	Pockets& P = *pockets_;
	auto pieces = [&](const auto& put, vector<double>* exact) { // cuts every line into small upright boxes, shared exactly between the small cells; returns the volume
		double sum = 0;
		#pragma omp parallel for schedule(dynamic, 256) reduction(+:sum)
		for(size_t i=0; i<g.beads.size(); i++) {
			const Bead& b = g.beads[i];
			const Vec3 p=scale*(b.a-mesh.source_center), d=scale*(b.b-b.a);
			const float l=length(d), w=scale*b.width, h=scale*b.height;
			if(!(l>0)||!(w>0)||!(h>0)) continue;
			const float area = std::max(w-0.2146f*h, 0.5f*w)*h, spread = area/h; // round sides
			sum += (double)l*area;
			const Vec3 side = {-d.y/l, d.x/l, 0};
			const bool along_x=std::fabs(d.y)<1e-3f*l, along_y=std::fabs(d.x)<1e-3f*l;
			const float most = along_x||along_y ? 4*smallest : 0.6f*smallest;
			const int nw=std::clamp((int)std::ceil(spread/most), 1, 200), nl=std::clamp((int)std::ceil(l/most), 1, 10000000);
			const float part = l*area/((float)nl*nw)/small_volume, even = std::sqrt(spread/nw*l/nl);
			const float size[3] = {along_x ? l/nl : along_y ? spread/nw : even, along_x ? spread/nw : along_y ? l/nl : even, h};
			for(int a=0; a<nl; a++) for(int c=0; c<nw; c++) {
				const Vec3 q = p+((a+0.5f)/nl)*d+(((c+0.5f)/nw-0.5f)*spread)*side;
				const float at[3]={q.x, q.y, q.z};
				int first[3], count[3];
				float weight[3][64];
				for(int k=0; k<3; k++) {
					const float from=(at[k]-0.5f*size[k])/H[k]+0.5f*m[k], to=from+size[k]/H[k];
					first[k] = (int)std::floor(from);
					for(count[k]=0; count[k]<64&&first[k]+count[k]<to; count[k]++) weight[k][count[k]] = std::max(0.0f, (std::min(to, first[k]+count[k]+1.0f)-std::max(from, (float)(first[k]+count[k])))/(to-from));
				}
				if(exact) { // amount, place and spread of the plastic in every cell
					int start[3], cells[3];
					double line[3][20][3]; // 1, x, x^2 over the part of the box that lies in this cell
					for(int k=0; k<3; k++) {
						const double from=((at[k]-0.5*size[k])/H[k]+0.5*m[k])/fine, to=from+(double)size[k]/H[k]/fine;
						start[k] = (int)std::floor(from);
						for(cells[k]=0; cells[k]<20&&start[k]+cells[k]<to; cells[k]++) {
							const double mid=start[k]+cells[k]+0.5, lo=std::max(from-mid, -0.5), hi=std::max(std::min(to-mid, 0.5), lo);
							line[k][cells[k]][0]=(hi-lo)/(to-from); line[k][cells[k]][1]=(hi*hi-lo*lo)/2/(to-from); line[k][cells[k]][2]=(hi*hi*hi-lo*lo*lo)/3/(to-from);
						}
					}
					for(int z=0; z<cells[2]; z++) for(int y=0; y<cells[1]; y++) for(int x=0; x<cells[0]; x++) {
						const int X=start[0]+x, Y=start[1]+y, Z=start[2]+z;
						if(X<0||Y<0||Z<0||X>=n[0]||Y>=n[1]||Z>=n[2]||P.found[X+Y*sy+Z*sz]<0) continue;
						double* const to = &(*exact)[27*(size_t)P.found[X+Y*sy+Z*sz]];
						for(int c=0; c<3; c++) for(int b=0; b<3; b++) for(int a=0; a<3; a++) {
							const double s = part/F*line[0][x][a]*line[1][y][b]*line[2][z][c];
							#pragma omp atomic
							to[a+3*b+9*c] += s;
						}
					}
				}
				for(int z=0; z<count[2]; z++) for(int y=0; y<count[1]; y++) for(int x=0; x<count[0]; x++) {
					const int X=first[0]+x, Y=first[1]+y, Z=first[2]+z;
					const float s = part*weight[0][x]*weight[1][y]*weight[2][z];
					if(s<=1e-6f||X<0||Y<0||Z<0||X>=m[0]||Y>=m[1]||Z>=m[2]) continue;
					put(X/fine+(Y/fine)*sy+(Z/fine)*sz, X%fine+fine*(Y%fine+fine*(Z%fine)), s, (int)b.kind);
				}
			}
		}
		return sum;
	};
	vector<uint8_t> touched(cells, 0);
	P.plastic = pieces([&](size_t c, int, float, int) {
		#pragma omp atomic write
		touched[c] = 1;
	}, nullptr);
	P.found.assign(cells, -1);
	size_t count = 0;
	for(size_t c=0; c<cells; c++) if(touched[c]) P.found[c] = (int32_t)count++;
	vector<float> small(count*F, 0);
	vector<double> exact(27*count, 0);
	vector<uint8_t> crossed(count, 0);
	P.share.assign(count, {0, 0, 0});
	pieces([&](size_t c, int o, float s, int kind) {
		const size_t f = P.found[c];
		const int k = kind==Bead::SPARSE ? 2 : kind==Bead::SOLID||kind==Bead::BRIDGE ? 1 : 0;
		#pragma omp atomic
		small[f*F+o] += s;
		#pragma omp atomic
		P.share[f][k] += s/F;
	}, &exact);
	vector<float> part(count, 0);
	#pragma omp parallel for
	for(size_t f=0; f<count; f++) for(int o=0; o<F; o++) { float& s = small[f*F+o]; if(s>1.02f) crossed[f] = 1; s = std::min(s, 1.0f); part[f] += s/F; } // where lines cross there isn't more than full
	for(size_t f=0; f<count; f++) P.whole += (double)part[f]*F*small_volume;
	// thin slivers of plastic belong to the fuller cell next to them, otherwise the solver becomes very slow
	mask.assign(cells, 0);
	const float least = 0.2f;
	vector<std::pair<float, size_t>> thin;
	for(size_t c=0; c<cells; c++) if(P.found[c]>=0) { const float s = part[P.found[c]]; if(s>=least) mask[c] = 1; else if(s>0.002f) thin.push_back({-s, c}); }
	std::sort(thin.begin(), thin.end());
	vector<std::pair<size_t, uint8_t>> moved; // sliver, side
	const ptrdiff_t step[3]={1, (ptrdiff_t)sy, (ptrdiff_t)sz};
	for(const auto& t : thin) {
		const size_t c = t.second;
		const int at[3]={(int)(c%sy), (int)(c/sy%n[1]), (int)(c/sz)};
		int best = -1;
		float most = 0;
		for(int a=0; a<3; a++) for(int side=0; side<2; side++) {
			if(side ? at[a]+1>=n[a] : at[a]<1) continue;
			const size_t o = c+(side ? step[a] : -step[a]);
			if(mask[o]&&part[P.found[o]]>most) { most = part[P.found[o]]; best = 2*a+side; }
		}
		if(best>=0) moved.push_back({c, (uint8_t)best});
		else if(-t.first>0.4f*least) mask[c] = 1;
	}
	auto target = [&](const std::pair<size_t, uint8_t>& q) { return q.first+(q.second&1 ? step[q.second/2] : -step[q.second/2]); };
	vector<uint8_t> more(cells, 0);
	for(const auto& q : moved) more[target(q)] = 1;
	P.number.assign(cells, -2);
	vector<size_t> where;
	for(size_t c=0; c<cells; c++) if(mask[c]) {
		if(part[P.found[c]]>0.997f&&!more[c]) P.number[c] = -1;
		else { P.number[c] = (int32_t)where.size(); where.push_back(c); }
	}
	P.cells.assign(where.size(), {});
	auto add = [&](Pockets::Cell& cell, size_t f, const int offset[3]) {
		if(!crossed[f]) { // exact; moved by "offset" cells
			double M[27];
			std::copy(&exact[27*f], &exact[27*f]+27, M);
			for(int a=0, s=1; a<3; a++, s*=3) if(offset[a]) for(int i=0; i<27; i++) if(i/s%3==0) { const double o=offset[a], one=M[i], x=M[i+s]; M[i+2*s] += 2*o*x+o*o*one; M[i+s] += o*one; }
			for(int i=0; i<27; i++) cell.m[i] += M[i];
			return;
		}
		for(int z=0; z<fine; z++) for(int y=0; y<fine; y++) for(int x=0; x<fine; x++) {
			const double w = small[f*F+x+fine*(y+fine*z)]/F;
			if(w<=0) continue;
			double power[3][3];
			const int at[3]={x, y, z};
			for(int a=0; a<3; a++) { const double s = (at[a]+0.5)/fine-0.5+offset[a]; power[a][0] = 1; power[a][1] = s; power[a][2] = s*s+1.0/(12*fine*fine); }
			for(int c=0; c<3; c++) for(int b=0; b<3; b++) for(int a=0; a<3; a++) cell.m[a+3*b+9*c] += w*power[0][a]*power[1][b]*power[2][c];
		}
	};
	#pragma omp parallel for schedule(static, 256)
	for(size_t i=0; i<where.size(); i++) {
		Pockets::Cell& cell = P.cells[i];
		const int none[3]={0, 0, 0};
		const size_t f = P.found[where[i]];
		add(cell, f, none);
		for(int k=0; k<8; k++) {
			float best = -1e30f;
			for(int z=0; z<fine; z++) for(int y=0; y<fine; y++) for(int x=0; x<fine; x++) {
				const float w = small[f*F+x+fine*(y+fine*z)];
				const float s = (cx[k] ? x : -x)+(cy[k] ? y : -y)+(cz[k] ? z : -z)-(w<0.5f ? 100 : 0)-(w<0.1f ? 100 : 0);
				if(s>best) { best = s; const int o[3]={x+cx[k], y+cy[k], z+cz[k]}; for(int a=0; a<3; a++) cell.at[k][a] = o[a]/(float)fine-0.5f; }
			}
		}
	}
	for(const auto& q : moved) {
		const int a=q.second/2;
		const size_t o = target(q);
		int offset[3]={0, 0, 0};
		offset[a] = q.second&1 ? -1 : 1;
		add(P.cells[P.number[o]], P.found[q.first], offset);
		for(int k=0; k<3; k++) P.share[P.found[o]][k] += P.share[P.found[q.first]][k];
	}
	for(Pockets::Cell& cell : P.cells) { cell.middle[0] = cell.m[1]/cell.m[0]; cell.middle[1] = cell.m[3]/cell.m[0]; cell.middle[2] = cell.m[9]/cell.m[0]; }
	part_.assign(cells, 0);
	bool any = false;
	for(size_t c=0; c<cells; c++) if(mask[c]) { any = true; part_[c] = P.number[c]>=0 ? (float)P.cells[P.number[c]].m[0] : 1; }
	return any;
}

Result Analysis::run(const TriMesh& mesh, const Features& features, const Part& part, const Watch& watch) {
	try { return calculate(mesh, features, part, watch); }
	catch(const Cancelled&) { Result r; r.cancelled = true; r.error = "Cancelled."; return r; }
}
const Mount mounts[] = {
	{"Perfectly stiff", Mount::STIFF, 0, 0, 0, "Doesn't move at all. The part looks a bit stiffer than it is, and too loaded at the edge of the anchor."},
	{"Metal", Mount::BODY, 200000, 0.3f, 0, "Screwed or clamped to thick steel. For a printed part that is nearly the same as perfectly stiff."},
	{"Wood", Mount::BODY, 700, 0.35f, 0, "Screwed to a wooden board or beam, across the grain."},
	{"Plastic", Mount::BODY, 2400, 0.36f, 0, "Screwed or glued to another thick printed part."},
	{"Rubber pad", Mount::LAYER, 1.2f, 0.4998f, 2, "On rubber of medium hardness (60 Shore A), 2 mm thick, that can't slide."},
	{"Foam tape", Mount::LAYER, 0.3f, 0.35f, 1.1f, "Double-sided mounting tape with 1.1 mm foam, for a short load. Under a load that stays it gives much more."},
	{"My own", Mount::OWN, 0, 0, 0, "Type how stiff it is."},
};
const int mount_count = sizeof(mounts)/sizeof(mounts[0]);
MountSpring mount_spring(const Patch& a, const TriMesh& mesh, const Features& features, float mm, double area) {
	const Mount& m = mounts[std::clamp(a.mount, 0, mount_count-1)];
	double radius = std::sqrt(std::max(area, 1e-9)/M_PI); // of a circle with this area
	if(a.kind==Patch::HOLE) { const int h = hole_at(mesh, features, mm, a.point); if(h>=0) radius = std::min(radius, (double)mm*features.holes[h].radius); }
	if(m.kind==Mount::BODY) { // average dent of a thick body under an even pressure on a circle (Timoshenko); sideways as Mindlin
		const double normal = 3*M_PI/16*m.stiffness/((1-m.squeeze*m.squeeze)*radius);
		return {normal, normal*2*(1-m.squeeze)/(2-m.squeeze)};
	}
	if(m.kind==Mount::LAYER) { // a thin layer that is glued to both sides. Rubber keeps its volume: it can only give way at the edge (Gent)
		const double G=m.stiffness, wide=2*G*(1-m.squeeze)/(1-2*m.squeeze), shape=radius/(2*m.thick), pad=3*G*(1+2*shape*shape);
		return {(m.squeeze>0.45f ? 1/(1/pad+1/wide) : wide)/m.thick, G/m.thick};
	}
	return {a.firm, a.firm};
}

Result Analysis::calculate(const TriMesh& mesh, const Features& features, const Part& part, const Watch& watch) {
	auto at_stage = [&](Stage stage, float share) { if(watch&&!watch(stage, share)) throw Cancelled(); };
	struct Unwatch { LinearSolver& s; ~Unwatch() { s.watch = nullptr; } } unwatch{solver_}; // it refers to what is in here
	float prepared=0, first=0, solved=0; // shares never fall, though the error sometimes does rise for a moment
	solver_.watch = [&](bool preparing, double v) {
		if(preparing) return prepared = std::max(prepared, (float)(0.25+0.75*v)), !watch||watch(PREPARING, prepared);
		if(first==0) first = std::max((float)v, 2e-6f);
		solved = std::clamp((float)(std::log(std::max(v, 1e-9)/first)/std::log(1e-6/first)), solved, 1.0f);
		return !watch||watch(SOLVING, solved);
	};
	const auto start = std::chrono::steady_clock::now();
	auto fail = [](const string& why) { Result r; r.error = why; return r; };
	if(part.anchors.empty()) return fail("Add an anchor: something has to hold the part.");
	if(part.forces.empty()) return fail("Add a force.");
	const Material& mat = part.material;

	// ---- what the matrix depends on
	string key = text("%.9g ", part.mm)+text("%.7g %.7g %.7g %d ", part.layers.x, part.layers.y, part.layers.z, part.detail)+text("%.9g %.9g ", mat.stiffness, mat.stiffness_z)+text("%.9g %.9g ", part.infill, part.infill<1 ? part.wall : 0)+text("%d ", part.infill<1 ? part.pattern : 0)+(part.gpu ? "gpu " : "cpu ")+(part.pockets ? "real " : "even ")+std::to_string((size_t)part.printed.get())+" ";
	key += std::to_string((size_t)mesh.v.data())+" "+std::to_string(mesh.v.size())+" "+text("%.9g %.9g ", mesh.v[0].x, mesh.v[mesh.v.size()/2].y);
	for(const Patch& a : part.anchors) key += text("%d %.7g ", (int)a.kind, a.radius)+text("%.7g %.7g ", a.point.x, a.point.y)+text("%.7g %.7g ", a.point.z, a.normal.x)+text("%.7g %.7g ", a.normal.y, a.normal.z)+text("%d %.7g ", a.mount, a.firm);
	const bool again = key==key_;
	key_.clear();
	const Vec3 size = (2*part.mm)*mesh.half;
	int* const n = base_.n;

	if(!again) {
		at_stage(DIVIDING, 0);
		base_ = Result();
		// ---- cells: choose their size so that the number of unknowns fits
		vector<uint8_t> mask;
		VoxelInfo info;
		auto grid = [&](double h) {
			const float L[3] = {size.x, size.y, size.z};
			for(int a=0; a<3; a++) n[a] = std::max(1, (int)std::lround(L[a]/h)); // whole cells along every side, so outer sizes are exact
			base_.cell = {std::max(L[0], 1e-3f)/n[0], std::max(L[1], 1e-3f)/n[1], std::max(L[2], 1e-3f)/n[2]};
			const float flat = 0.02f*(float)h; // a completely flat model
			base_.cell = {std::max(base_.cell.x, flat), std::max(base_.cell.y, flat), std::max(base_.cell.z, flat)};
			vector<Vec3> points(mesh.v.size());
			for(size_t i=0; i<points.size(); i++) points[i] = {mesh.v[i].x*part.mm/base_.cell.x, mesh.v[i].y*part.mm/base_.cell.y, mesh.v[i].z*part.mm/base_.cell.z};
			mask.assign((size_t)n[0]*n[1]*n[2], 0);
			info = voxelize(points, n[0], n[1], n[2], mask.data());
		};
		auto unknowns = [&] {
			size_t count = 0;
			const size_t sy=n[0], sz=(size_t)n[0]*n[1];
			#pragma omp parallel for reduction(+:count)
			for(int k=0; k<=n[2]; k++) for(int j=0; j<=n[1]; j++) for(int i=0; i<=n[0]; i++) {
				bool any = false;
				for(int c=0; c<8&&!any; c++) { const int a=i-cx[c], b=j-cy[c], d=k-cz[c]; any = a>=0&&b>=0&&d>=0&&a<n[0]&&b<n[1]&&d<n[2]&&mask[a+b*sy+d*sz]; }
				count += any;
			}
			return 3*count;
		};
		const bool pocketed = part.printed&&mat.printed&&part.pockets;
		pockets_.reset();
		const double target = details[std::clamp(part.detail, 0, detail_count-1)].unknowns, smallest = std::cbrt((double)size.x*size.y*size.z/60e6)+1e-6; // at most 60 million cells in the box
		double h = std::max(smallest, part.mm/64.0);
		if(pocketed) { // choose the blocks by the plastic, not by the outer shape
			const GCode& g = *part.printed;
			const float scale = part.mm/mesh.source_size;
			double plastic = 0;
			for(const Bead& b : g.beads) plastic += (double)length(b.b-b.a)*b.width*b.height;
			const double finest = std::max(smallest, 0.5*scale*std::max(g.line, 0.1f));
			h = std::max(finest, std::cbrt(6*plastic*scale*scale*scale/target));
			for(int pass=0; pass<6; pass++) {
				at_stage(DIVIDING, 0.07f*pass);
				const float L[3] = {size.x, size.y, size.z};
				for(int a=0; a<3; a++) n[a] = std::max(1, (int)std::lround(L[a]/h));
				base_.cell = {L[0]/n[0], L[1]/n[1], L[2]/n[2]};
				pockets_ = std::make_shared<Pockets>();
				if(!fill_pockets(g, mesh, part.mm, mask)) return fail("There is no plastic in this G-code.");
				const double ratio = unknowns()/target;
				if((ratio>0.9&&ratio<1.05)||(ratio<=1.05&&h<=finest*1.001)) break;
				h = std::max(finest, h*std::pow(ratio/0.98, 0.42));
			}
			info = VoxelInfo();
			info.watertight = true;
			info.solid_cells = 0;
			for(const uint8_t q : mask) info.solid_cells += q;
			cut_.assign(mask.size(), -1);
			cuts_.clear();
			base_.pockets = true;
			const float block = std::cbrt(base_.cell.x*base_.cell.y*base_.cell.z);
			base_.cells_per_line = scale*g.line/block;
			if(g.infill>0.01f&&g.infill<0.9f) base_.cells_per_pocket = scale*g.line*(2/g.infill-1)/block; // two crossing sets of lines
		} else for(int pass=0; pass<6; pass++) {
			at_stage(DIVIDING, 0.07f*pass);
			grid(h);
			const double ratio = target/std::max<size_t>(unknowns(), 1);
			if(ratio>0.93&&ratio<1.08) break;
			const double next = std::max(smallest, h*std::pow(1/ratio, ratio>1.5||ratio<0.7 ? 0.36 : 0.33));
			if(std::fabs(next/h-1)<0.004) break;
			h = next;
		}
		if(info.solid_cells==0) return fail("There is no solid material in this model.");
		if(!info.watertight) base_.warning = "The model has holes in its surface; they were patched.";

		auto look_closer = [&] { // a wall is rarely a whole number of cells thick, and bending depends on its thickness to the power of 3
			const size_t cells = mask.size();
			const int fine = std::clamp((int)std::cbrt(8e7/cells), 1, 8);
			part_.assign(cells, 1);
			cut_.assign(cells, -1);
			cuts_.clear();
			vector<uint32_t> box(cells, 0); // 6 x 4 bits: from and to along x y z, both + 2
			vector<std::pair<size_t, uint32_t>> slivers;
			auto pack = [](const int lo[3], const int hi[3]) { uint32_t b = 0; for(int a=0; a<3; a++) b |= (uint32_t)(lo[a]+2)<<(8*a)|(uint32_t)(hi[a]+2)<<(8*a+4); return b; };
			auto unpack = [](uint32_t b, int lo[3], int hi[3]) { for(int a=0; a<3; a++) { lo[a] = (int)(b>>(8*a)&15)-2; hi[a] = (int)(b>>(8*a+4)&15)-2; } };
			if(fine>1) {
				vector<uint8_t> small((size_t)n[0]*n[1]*n[2]*fine*fine*fine, 0);
				vector<Vec3> points(mesh.v.size());
				for(size_t i=0; i<points.size(); i++) points[i] = {mesh.v[i].x*part.mm*fine/base_.cell.x, mesh.v[i].y*part.mm*fine/base_.cell.y, mesh.v[i].z*part.mm*fine/base_.cell.z};
				voxelize(points, n[0]*fine, n[1]*fine, n[2]*fine, small.data());
				size_t solid_cells = 0;
				#pragma omp parallel for reduction(+:solid_cells)
				for(int k=0; k<n[2]; k++) for(int j=0; j<n[1]; j++) for(int i=0; i<n[0]; i++) {
					const size_t c = i+n[0]*(j+(size_t)n[1]*k);
					int count=0, lo[3]={fine, fine, fine}, hi[3]={-1, -1, -1};
					for(int z=0; z<fine; z++) for(int y=0; y<fine; y++) {
						const uint8_t* row = &small[(size_t)i*fine+(size_t)n[0]*fine*((size_t)j*fine+y+(size_t)n[1]*fine*((size_t)k*fine+z))];
						for(int x=0; x<fine; x++) if(row[x]) {
							const int at[3]={x, y, z};
							count++;
							for(int a=0; a<3; a++) { lo[a] = std::min(lo[a], at[a]); hi[a] = std::max(hi[a], at[a]); }
						}
					}
					const float share = (float)count/(fine*fine*fine);
					if(share>=0.25f) mask[c] = 1; // thinner slivers would make the solver very slow
					for(int a=0; a<3; a++) hi[a]++;
					if(!mask[c]) {
						#pragma omp critical
						if(count) { slivers.push_back({c, pack(lo, hi)}); part_[c] = share; }
						continue;
					}
					solid_cells++;
					part_[c] = std::max(share, 0.25f);
					bool whole = true;
					for(int a=0; a<3; a++) whole = whole&&lo[a]==0&&hi[a]==fine;
					if(count>0&&!whole) box[c] = pack(lo, hi);
				}
				info.solid_cells = solid_cells;
				if(unknowns()>1.06*target&&h<0.2*part.mm) return false; // it grew too much for the graphics card
				std::sort(slivers.begin(), slivers.end());
				const size_t steps[3]={1, (size_t)n[0], (size_t)n[0]*n[1]};
				for(const auto& q : slivers) { // too thin for a cell of its own: the cell below gets thicker instead
					int lo[3], hi[3], at[3]={(int)(q.first%n[0]), (int)(q.first/n[0]%n[1]), (int)(q.first/steps[2])};
					unpack(q.second, lo, hi);
					for(int a=0; a<3; a++) {
						const int b=(a+1)%3, c=(a+2)%3;
						if(hi[a]-lo[a]>2||hi[b]-lo[b]<fine||hi[c]-lo[c]<fine||(lo[a]>0&&hi[a]<fine)) continue;
						const bool up = lo[a]==0; // it lies on the cell before
						if(up ? at[a]==0 : at[a]==n[a]-1) continue;
						const size_t o = up ? q.first-steps[a] : q.first+steps[a];
						if(!mask[o]) continue;
						int from[3]={0, 0, 0}, to[3]={fine, fine, fine};
						if(box[o]) unpack(box[o], from, to);
						if(up ? to[a]!=fine : from[a]!=0) continue;
						if(up) to[a] += hi[a]; else from[a] -= fine-lo[a];
						box[o] = pack(from, to);
						part_[o] += part_[q.first];
						break;
					}
				}
				std::map<uint32_t, int32_t> known;
				for(size_t c=0; c<cells; c++) if(box[c]) {
					const auto k = known.emplace(box[c], (int32_t)cuts_.size());
					if(k.second) {
						const double H[3]={base_.cell.x, base_.cell.y, base_.cell.z};
						double lo[3], hi[3];
						int from[3], to[3];
						unpack(box[c], from, to);
						for(int a=0; a<3; a++) { lo[a] = (double)from[a]/fine; hi[a] = (double)to[a]/fine; }
						cuts_.push_back(std::make_shared<Cut>(Element::solid(mat), across_layers(part), 0, H, lo, hi));
					}
					cut_[c] = k.first->second;
				}
			}
			return true;
		};
		at_stage(DIVIDING, 0.45f);
		if(!pocketed) for(int pass=0; pass<4&&!look_closer(); pass++) { at_stage(DIVIDING, 0.55f+0.1f*pass); h *= std::cbrt(1.02*unknowns()/target); grid(h); }

		at_stage(DIVIDING, 0.9f);
		// ---- keep only what hangs together with an anchor
		const size_t sy=n[0], sz=(size_t)n[0]*n[1], cells=mask.size(), nodes=(size_t)(n[0]+1)*(n[1]+1)*(n[2]+1);
		vector<int32_t> piece(cells, -1);
		int pieces = 0;
		vector<size_t> todo;
		for(size_t s=0; s<cells; s++) {
			if(!mask[s]||piece[s]>=0) continue;
			piece[s] = pieces;
			todo.assign(1, s);
			while(!todo.empty()) {
				const size_t c = todo.back();
				todo.pop_back();
				const int i=(int)(c%sy), j=(int)(c/sy%n[1]), k=(int)(c/sz);
				auto go = [&](bool inside, size_t o) { if(inside&&mask[o]&&piece[o]<0) { piece[o] = pieces; todo.push_back(o); } };
				go(i>0, c-1); go(i+1<n[0], c+1); go(j>0, c-sy); go(j+1<n[1], c+sy); go(k>0, c-sz); go(k+1<n[2], c+sz);
			}
			pieces++;
		}
		base_.solid = mask;
		base_.used.assign(nodes, 0);
		auto mark_nodes = [&] {
			std::fill(base_.used.begin(), base_.used.end(), 0);
			for(int k=0; k<n[2]; k++) for(int j=0; j<n[1]; j++) for(int i=0; i<n[0]; i++) if(base_.solid[i+j*sy+k*sz]) for(int c=0; c<8; c++) base_.used[base_.index(i+cx[c], j+cy[c], k+cz[c])]++; // 8: inside
		};
		mark_nodes();
		number_.assign(nodes, 0);
		vector<vector<Vec3>> held(pieces);
		held_.assign(nodes, 0);
		std::map<size_t, std::array<double, 6>> spring; // per node
		const float line = part.printed&&part.printed->line>0 ? part.mm/std::max(mesh.source_size, 1e-6f)*part.printed->line : mat.printed ? part.line : 0.45f;
		for(const Patch& a : part.anchors) {
			const vector<PatchTriangle> triangles = cover(mesh, features, part.mm, a, 0.6f*std::min({base_.cell.x, base_.cell.y, base_.cell.z}));
			double area = 0;
			for(const PatchTriangle& t : triangles) area += 0.5*length(cross(t.p[1]-t.p[0], t.p[2]-t.p[0]));
			const MountSpring firm = mount_spring(a, mesh, features, part.mm, area);
			// The load at a stiff edge only spreads over stiffness of the part/springs. If that is less than a printed line it is as good as perfectly stiff
			// In a hole the springs also pull, a screw only pushes: what they do to the wall right there still means nothing
			const uint8_t how = a.mount&&a.kind==Patch::HOLE ? HELD_IN_HOLE : a.mount&&mat.stiffness>2*line*std::max(firm.normal, firm.sideways) ? HELD_SOFTLY : HELD_FIRMLY;
			for(const PatchTriangle& t : triangles) {
				const Vec3 c = (1.0f/3)*(t.p[0]+t.p[1]+t.p[2]);
				const int I=(int)std::lround(c.x/base_.cell.x+0.5f*n[0]), J=(int)std::lround(c.y/base_.cell.y+0.5f*n[1]), K=(int)std::lround(c.z/base_.cell.z+0.5f*n[2]);
				size_t best = SIZE_MAX;
				float nearest = 1e30f;
				for(int z=-1; z<=1; z++) for(int y=-1; y<=1; y++) for(int x=-1; x<=1; x++) {
					const int i=I+x, j=J+y, k=K+z;
					if(i<0||j<0||k<0||i>n[0]||j>n[1]||k>n[2]) continue;
					const size_t q = base_.index(i, j, k);
					const float d = length(base_.node(i, j, k)-c);
					if(base_.used[q]&&base_.used[q]<8&&d<nearest) { nearest = d; best = q; }
				}
				if(best!=SIZE_MAX) {
					held_[best] = std::max(held_[best], how);
					if(!a.mount) spring[best][0] = INFINITY; // doesn't move at all
					else {
						const Vec3 m = cross(t.p[1]-t.p[0], t.p[2]-t.p[0]);
						const double l=length(m), side=0.5*l*firm.sideways, more=0.5*l*(firm.normal-firm.sideways)/std::max(l*l, 1e-30);
						auto& k = spring[best];
						k[0] += side+more*m.x*m.x; k[1] += side+more*m.y*m.y; k[2] += side+more*m.z*m.z;
						k[3] += more*m.x*m.y; k[4] += more*m.y*m.z; k[5] += more*m.x*m.z;
					}
				}
				if(best!=SIZE_MAX&&number_[best]==0) {
					number_[best] = -1;
					const int i=(int)(best%(n[0]+1)), j=(int)(best/(n[0]+1)%(n[1]+1)), k=(int)(best/((size_t)(n[0]+1)*(n[1]+1)));
					for(int e=0; e<8; e++) { const int x=i-cx[e], y=j-cy[e], z=k-cz[e]; if(x>=0&&y>=0&&z>=0&&x<n[0]&&y<n[1]&&z<n[2]&&mask[x+y*sy+z*sz]) { held[piece[x+y*sy+z*sz]].push_back(base_.node(i, j, k)); break; } }
				}
			}
		}
		// three points that are not on a line hold a piece
		vector<uint8_t> firm(pieces, 0);
		size_t held_nodes = 0;
		for(int p=0; p<pieces; p++) {
			held_nodes += held[p].size();
			if(held[p].size()<3) continue;
			Vec3 a=held[p][0], b=a;
			for(const Vec3& q : held[p]) if(length(q-a)>length(b-a)) b = q;
			const Vec3 e = (1/std::max(length(b-a), 1e-9f))*(b-a);
			for(const Vec3& q : held[p]) if(length(cross(q-a, e))>0.5f*std::min({base_.cell.x, base_.cell.y, base_.cell.z})) firm[p] = 1;
		}
		size_t loose = 0;
		for(size_t c=0; c<cells; c++) if(mask[c]&&!firm[piece[c]]) { base_.solid[c] = 0; loose++; }
		base_.cells = info.solid_cells-loose;
		if(base_.cells==0) return fail(held_nodes ? "The anchor is too small to hold the part. Make it larger." : "The anchor doesn't touch the part.");
		if(loose>(pocketed ? 0.02 : 0.002)*info.solid_cells) base_.warning = text("%.0f %% of the model is not connected to an anchor and is ignored.", 100.0*loose/info.solid_cells);
		mark_nodes();

		// ---- infill: full strength near the surface, less inside
		fill_ = part_; // cut cells are smaller already
		for(size_t c=0; c<cells; c++) if(cut_[c]>=0) fill_[c] = std::min(1.0f, part_[c]/(float)cuts_[cut_[c]]->volume);
		const float mean = std::cbrt(base_.cell.x*base_.cell.y*base_.cell.z);
		const bool lines = part.printed&&mat.printed;
		double line_volume = 0;
		infill_.reset();
		sparse_.clear();
		double full = 0; // cells
		for(size_t c=0; c<cells; c++) if(base_.solid[c]) full += part_[c];
		if(pocketed) {
			std::fill(fill_.begin(), fill_.end(), 1.0f); // the pockets are in the stiffness of the cells already
			line_volume = pockets_->plastic;
			double counted = 0;
			for(size_t c=0; c<cells; c++) if(base_.solid[c]) counted += part_[c];
			base_.lost = (float)std::max(0.0, 1-counted*base_.cell.x*base_.cell.y*base_.cell.z/pockets_->whole);
			const double H[3]={base_.cell.x, base_.cell.y, base_.cell.z};
			Pockets& P = *pockets_;
			P.math = std::make_unique<PocketMath>(H, Element(mat, across_layers(part), H).C);
			P.middle.assign(144*P.cells.size(), 0);
			#pragma omp parallel for schedule(static, 256)
			for(size_t i=0; i<P.cells.size(); i++) {
				double M[9][24], mean[6][9], S[6][24];
				P.math->solve(P.cells[i].m, nullptr, M, mean);
				const double at[3]={P.cells[i].middle[0], P.cells[i].middle[1], P.cells[i].middle[2]};
				P.math->stretch(at, M, mean, S);
				for(int a=0; a<6; a++) for(int j=0; j<24; j++) P.middle[144*i+24*a+j] = (float)S[a][j];
			}
			base_.kind.assign(cells, PLACE_WALL);
			for(size_t c=0; c<cells; c++) if(base_.solid[c]) {
				const auto& s = P.share[P.found[c]];
				const float infill = s[2]/std::max(s[0]+s[1]+s[2], 1e-9f);
				base_.kind[c] = infill>0.85f ? PLACE_INFILL : infill>0.15f ? PLACE_JOINT : s[1]>s[0] ? PLACE_SKIN : PLACE_WALL;
			}
		} else if(lines) line_volume = fill_from_lines(part, mesh);
		else if(part.infill<0.995f&&mat.printed) {
			vector<float> depth(cells, 0); // of the cell middle below the surface; the first cell may be partly full
			const float d[3]={base_.cell.x, base_.cell.y, base_.cell.z};
			const size_t step[3]={1, sy, sz};
			for(size_t c=0; c<cells; c++) depth[c] = base_.solid[c] ? 1e30f : 0;
			for(int a=0; a<3; a++) for(int z=0; z<n[2]; z++) for(int y=0; y<n[1]; y++) for(int x=0; x<n[0]; x++) { // straight distances; walls are measured straight as well
				const int at[3]={x, y, z};
				const size_t c = x+y*sy+z*sz;
				if(at[a]==0||!base_.solid[c]) { // start of a line
					float run=0, last=0;
					for(int i=at[a]; i<n[a]; i++) { const size_t q=c+(i-at[a])*step[a]; if(!base_.solid[q]) { if(i>at[a]) break; continue; } run += 0.5f*(last+part_[q])*d[a]; last = part_[q]; depth[q] = std::min(depth[q], run); }
				}
				if(at[a]==n[a]-1||!base_.solid[c]) {
					float run=0, last=0;
					for(int i=at[a]; i>=0; i--) { const size_t q=c-(at[a]-i)*step[a]; if(!base_.solid[q]) { if(i<at[a]) break; continue; } run += 0.5f*(last+part_[q])*d[a]; last = part_[q]; depth[q] = std::min(depth[q], run); }
				}
			}
			prepare_infill(part, (Pattern)part.pattern, part.infill);
			full = 0;
			for(size_t c=0; c<cells; c++) if(base_.solid[c]) {
				const float shell = std::clamp((part.wall-depth[c])/mean+0.5f, 0.0f, 1.0f); // share of the cell inside of the wall
				sparse_[c] = fill_[c]*(1-shell);
				fill_[c] *= shell;
				full += part_[c]*(shell+(1-shell)*part.infill);
			}
		}
		if(lines) full = line_volume/((double)base_.cell.x*base_.cell.y*base_.cell.z);
		base_.grams = (float)(full*base_.cell.x*base_.cell.y*base_.cell.z*0.001);

		// ---- equations
		at_stage(PREPARING, 0);
		int free = 0;
		auto springy = [&](size_t q) { const auto k = spring.find(q); return k!=spring.end()&&std::isfinite(k->second[0]); };
		for(size_t q=0; q<nodes; q++) number_[q] = !base_.used[q] ? -2 : number_[q]==-1&&!springy(q) ? -1 : free++;
		if(free==0) return fail("The whole part is anchored, so nothing can bend.");
		base_.unknowns = 3*(size_t)free;
		where_.resize(free);
		for(size_t q=0; q<nodes; q++) if(number_[q]>=0) where_[number_[q]] = q;
		springs_.clear();
		for(const auto& k : spring) if(number_[k.first]>=0) springs_.push_back({number_[k.first], k.second});
		give_to_solver(part);
	}

	// ---- forces
	Result r = base_;
	r.grams = base_.grams*mat.density;
	vector<double> rhs(base_.unknowns, 0.0), x;
	vector<uint8_t> near_load(number_.size(), 0);
	const float smallest_cell = std::min({r.cell.x, r.cell.y, r.cell.z});
	double held_force=0, all_force=0;
	for(const Force& f : part.forces) {
		vector<std::pair<size_t, double>> share;
		double total=0, missed=0;
		for(const PatchTriangle& t : cover(mesh, features, part.mm, f.place, 0.6f*smallest_cell)) {
			const Vec3 c = (1.0f/3)*(t.p[0]+t.p[1]+t.p[2]);
			const double area = 0.5*length(cross(t.p[1]-t.p[0], t.p[2]-t.p[0]));
			const int I=(int)std::lround(c.x/r.cell.x+0.5f*n[0]), J=(int)std::lround(c.y/r.cell.y+0.5f*n[1]), K=(int)std::lround(c.z/r.cell.z+0.5f*n[2]);
			size_t best = SIZE_MAX;
			float nearest = 1e30f;
			for(int z=-1; z<=1; z++) for(int y=-1; y<=1; y++) for(int a=-1; a<=1; a++) {
				const int i=I+a, j=J+y, k=K+z;
				if(i<0||j<0||k<0||i>n[0]||j>n[1]||k>n[2]) continue;
				const size_t q = r.index(i, j, k);
				const float d = length(r.node(i, j, k)-c);
				if(r.used[q]&&r.used[q]<8&&d<nearest) { nearest = d; best = q; }
			}
			if(best==SIZE_MAX) { missed += area; continue; }
			share.push_back({best, area});
			total += area;
		}
		if(!(total>0)) return fail(missed>0 ? "A force pushes on something that isn't connected to an anchor." : "A force doesn't touch the part.");
		const Vec3 d = f.direction();
		for(const auto& s : share) {
			const double w = f.newton*s.second/total;
			near_load[s.first] = 1;
			all_force += w;
			if(number_[s.first]<0) { held_force += w; continue; }
			const size_t q = 3*(size_t)number_[s.first];
			rhs[q] += w*d.x; rhs[q+1] += w*d.y; rhs[q+2] += w*d.z;
		}
	}
	double load = 0;
	for(double v : rhs) load += v*v;
	r.move.assign(number_.size(), {});
	r.usage.assign(number_.size(), 0);
	if(!(load>0)) return fail(held_force>0.5*all_force ? "The force pushes right on the anchor. Move one of them." : "All forces are zero.");
	if(held_force>0.2*all_force) r.warning = "Part of the force pushes right on an anchor.";
	double error = 0;
	at_stage(SOLVING, 0);
	try { solver_.solve(rhs, x, r.iterations, error); }
	catch(const Cancelled&) { key_ = key; throw; } // grid and matrix are fine and can be used again
	if(!(error<1e-3)) return fail("The calculation didn't settle. Try a larger anchor or another detail level.");
	key_ = key;
	rhs_ = rhs;
	x_ = x;
	r.device = solver_.device();
	#pragma omp parallel for
	for(size_t q=0; q<number_.size(); q++) if(number_[q]>=0) { const double* u = &x[3*(size_t)number_[q]]; r.move[q] = {(float)u[0], (float)u[1], (float)u[2]}; }

	at_stage(FINDING, 0);
	// ---- stress at the nodes: average of the cells around them
	const double H[3]={r.cell.x, r.cell.y, r.cell.z};
	const Vec3 layer = across_layers(part);
	const Element e(mat, layer, H);
	const size_t sy=n[0], sz=(size_t)n[0]*n[1];
	double SB[8][6][24]; // movement -> stress
	for(int c=0; c<8; c++) for(int i=0; i<6; i++) for(int j=0; j<24; j++) { SB[c][i][j] = 0; for(int k=0; k<6; k++) SB[c][i][j] += e.C[i][k]*e.corner[c][k][j]; }
	vector<float> stress(6*number_.size(), 0), weight(number_.size(), 0);
	vector<float> stress_in, weight_in; // the same for averaged infill
	if(infill_) { stress_in.assign(stress.size(), 0); weight_in.assign(weight.size(), 0); }
	for(int color=0; color<2; color++) {
		#pragma omp parallel for schedule(dynamic)
		for(int k=color; k<n[2]; k+=2) for(int j=0; j<n[1]; j++) for(int i=0; i<n[0]; i++) {
			const size_t c = i+j*sy+k*sz;
			if(!r.solid[c]) continue;
			double u[24];
			size_t q[8];
			for(int a=0; a<8; a++) { q[a] = r.index(i+cx[a], j+cy[a], k+cz[a]); const int32_t f = number_[q[a]]; for(int g=0; g<3; g++) u[3*a+g] = f>=0 ? x[3*(size_t)f+g] : 0; } // not from r.move: on a soft mount it moves so far that a float has too few digits
			if(pockets_&&pockets_->number[c]>=0) { // at the outermost plastic
				const Pockets::Cell& cell = pockets_->cells[pockets_->number[c]];
				double M[9][24], mean[6][9], S[6][24];
				pockets_->math->solve(cell.m, nullptr, M, mean);
				for(int a=0; a<8; a++) {
					const double at[3]={cell.at[a][0], cell.at[a][1], cell.at[a][2]};
					pockets_->math->stretch(at, M, mean, S);
					double stretch[6];
					for(int s=0; s<6; s++) { stretch[s] = 0; for(int b=0; b<24; b++) stretch[s] += S[s][b]*u[b]; }
					for(int s=0; s<6; s++) { double t = 0; for(int b=0; b<6; b++) t += e.C[s][b]*stretch[b]; stress[6*q[a]+s] += (float)(t*cell.m[0]); }
					weight[q[a]] += (float)cell.m[0];
				}
				continue;
			}
			if(cut_[c]>=0) { // the surface is somewhere inside of this cell: take the stress there
				const Cut& cut = *cuts_[cut_[c]];
				const double share = fill_[c]*cut.volume;
				for(int a=0; a<8; a++) {
					double stretch[6];
					for(int s=0; s<6; s++) { stretch[s] = 0; for(int b=0; b<24; b++) stretch[s] += cut.corner[a][s][b]*u[b]; }
					for(int s=0; s<6; s++) { double t = 0; for(int b=0; b<6; b++) t += e.C[s][b]*stretch[b]; stress[6*q[a]+s] += (float)(t*share); }
					weight[q[a]] += (float)share;
					if(infill_&&sparse_[c]>0) {
						const double part = sparse_[c]*cut.volume;
						for(int s=0; s<6; s++) { double t = 0; for(int b=0; b<6; b++) t += infill_->cell->C[s][b]*stretch[b]; stress_in[6*q[a]+s] += (float)(t*part); }
						weight_in[q[a]] += (float)part;
					}
				}
				continue;
			}
			for(int a=0; a<8; a++) {
				for(int s=0; s<6; s++) { double t = 0; for(int b=0; b<24; b++) t += SB[a][s][b]*u[b]; stress[6*q[a]+s] += (float)(t*fill_[c]); }
				weight[q[a]] += fill_[c];
				if(infill_&&sparse_[c]>0) {
					double stretch[6];
					for(int s=0; s<6; s++) { stretch[s] = 0; for(int b=0; b<24; b++) stretch[s] += e.corner[a][s][b]*u[b]; }
					for(int s=0; s<6; s++) { double t = 0; for(int b=0; b<6; b++) t += infill_->cell->C[s][b]*stretch[b]; stress_in[6*q[a]+s] += (float)(t*sparse_[c]); }
					weight_in[q[a]] += sparse_[c];
				}
			}
		}
	}
	auto usage_from = [&](const double s[6], const double in[6], double W, double Wi, uint8_t& split) { // s, in: average stress in solid plastic and in averaged infill, W, Wi: how much of both there is
		double bulk=0, bond=0;
		if(W>0&&(!infill_||W>0.02*Wi)) usage_of(s, mat, layer, bulk, bond); // a trace of solid plastic doesn't count
		if(infill_&&Wi>0.02*W) {
			double a, b;
			infill_->usage(in, mat, a, b);
			if(std::max(a, b)>std::max(bulk, bond)) { bulk = a; bond = b; }
		}
		split = bond>bulk;
		return (float)std::max(bulk, bond);
	};
	const int nx=n[0]+1, ny=n[1]+1, nz=n[2]+1;
	auto place_of = [&](size_t q, int at[3]) { at[0]=(int)(q%nx); at[1]=(int)(q/nx%ny); at[2]=(int)(q/((size_t)nx*ny)); };
	vector<uint8_t> layers(number_.size(), 0);
	vector<float> raw(number_.size(), 0); // load of every single node
	#pragma omp parallel for
	for(size_t q=0; q<number_.size(); q++) if(weight[q]>0||(infill_&&weight_in[q]>0)) {
		double s[6]={}, in[6]={};
		if(weight[q]>0) for(int i=0; i<6; i++) s[i] = stress[6*q+i]/weight[q];
		if(infill_&&weight_in[q]>0) for(int i=0; i<6; i++) in[i] = stress_in[6*q+i]/weight_in[q];
		raw[q] = usage_from(s, in, weight[q], infill_ ? weight_in[q] : 0, layers[q]);
	}
	// ---- weakest spots. Right at anchors and forces the numbers are meaningless: there the model has sharp jumps that reality has not.
	vector<uint8_t> skip(number_.size(), 0);
	const float keep_off = std::max(1.5f*std::max({r.cell.x, r.cell.y, r.cell.z}), 0.01f*part.mm);
	const int rx=(int)(keep_off/r.cell.x), ry=(int)(keep_off/r.cell.y), rz=(int)(keep_off/r.cell.z);
	for(size_t q=0; q<number_.size(); q++) if(r.used[q]&&(held_[q]>HELD_SOFTLY||near_load[q])) {
		const int i=(int)(q%nx), j=(int)(q/nx%ny), k=(int)(q/((size_t)nx*ny));
		for(int c=std::max(k-rz, 0); c<=std::min(k+rz, nz-1); c++) for(int b=std::max(j-ry, 0); b<=std::min(j+ry, ny-1); b++) for(int a=std::max(i-rx, 0); a<=std::min(i+rx, nx-1); a++) {
			const float dx=(a-i)*r.cell.x, dy=(b-j)*r.cell.y, dz=(c-k)*r.cell.z;
			if(dx*dx+dy*dy+dz*dz<=keep_off*keep_off) skip[r.index(a, b, c)] |= near_load[q] ? 3 : 1; // 2: at a force
		}
	}
	skip_ = skip;
	at_stage(FINDING, 0.3f);
	vector<float> nodes(number_.size(), 0); // the blocks make stairs of slanted surfaces, with too much load in their corners and too little on their edges: average along the surface
	{
		float highest = 0;
		#pragma omp parallel for schedule(dynamic) reduction(max:highest)
		for(int k=0; k<nz; k++) for(int j=0; j<ny; j++) for(int i=0; i<nx; i++) {
			const size_t q = r.index(i, j, k);
			if(!r.used[q]) continue;
			float sum=raw[q], total=1;
			if(r.used[q]!=8) { sum = total = 0; for(int c=std::max(k-1, 0); c<=std::min(k+1, nz-1); c++) for(int b=std::max(j-1, 0); b<=std::min(j+1, ny-1); b++) for(int a=std::max(i-1, 0); a<=std::min(i+1, nx-1); a++) {
				const size_t o = r.index(a, b, c);
				if(!r.used[o]||r.used[o]==8) continue;
				const float w = 1.0f/(1<<(abs(a-i)+abs(b-j)+abs(c-k)));
				sum += w*raw[o];
				total += w;
			} }
			nodes[q] = sum/total;
			if(!skip[q]) highest = std::max(highest, nodes[q]);
		}
		highest_ = highest;
	}
	// ---- load of a spot instead of a single node. At a sharp corner the stress of a node grows without limit with finer blocks, the average
	// over a volume does not. But that is too low where a part bends, because it reaches into the depth. A(R): average over a ball around the
	// node, weight falling to 0 at R. 2 A(R)-A(2R) is exact for every stress that changes evenly, and still has a limit in a corner.
	// With R = 2 lines this is there the stress about half a line away from the corner, which the "theory of critical distances" (Taylor) uses
	// for a material whose own length is one line. Metal starts to give at its surface, so there only sharp corners are averaged, over 0.45 mm.
	const float h[3]={r.cell.x, r.cell.y, r.cell.z}, block=std::cbrt(h[0]*h[1]*h[2]);
	const float line = part.printed&&part.printed->line>0 ? part.mm/std::max(mesh.source_size, 1e-6f)*part.printed->line : mat.printed ? part.line : 0.45f;
	const float R=2*line, reach=std::max(R, 2*block); // coarse blocks can't show such a small spot
	r.spot = line;
	r.coarse = reach>1.2f*R;
	vector<float> thick(r.solid.size(), 1e9f); // of the part at every cell, the shortest way through it along the grid
	for(int a=0; a<3; a++) {
		const size_t step = a==0 ? 1 : a==1 ? sy : sz;
		for(size_t c=0; c<r.solid.size(); c++) if(r.solid[c]) {
			const int at = (int)(a==0 ? c%sy : a==1 ? c/sy%n[1] : c/sz);
			if(at>0&&r.solid[c-step]) continue;
			float l = 0;
			size_t e = c;
			for(int m=at; m<n[a]&&r.solid[e]; m++, e+=step) l += std::min(part_[e], 1.0f)*h[a];
			for(size_t q=c; q!=e; q+=step) thick[q] = std::min(thick[q], l);
		}
	}
	vector<Vec3> outwards(number_.size()); // from the plastic, 0 inside
	for(int k=0; k<n[2]; k++) for(int j=0; j<n[1]; j++) for(int i=0; i<n[0]; i++) {
		const size_t c = i+j*sy+k*sz;
		if(!r.solid[c]) continue;
		const float w = std::min(part_[c], 1.0f);
		for(int a=0; a<8; a++) { Vec3& m = outwards[r.index(i+cx[a], j+cy[a], k+cz[a])]; m = m+Vec3{cx[a] ? w : -w, cy[a] ? w : -w, cz[a] ? w : -w}; }
	}
	for(Vec3& m : outwards) { const float l = length(m); m = l>0.6f ? (1/l)*m : Vec3{}; }
	struct Mean { double s[6]={}, in[6]={}, W=0, Wi=0; };
	auto average = [&](size_t q, float radius, bool surface) { // surface: only places that look the same way, for parts too thin for a ball
		Mean m;
		int at[3], step[3], far[3];
		place_of(q, at);
		for(int a=0; a<3; a++) { step[a] = std::max(1, (int)(radius/h[a]/3)); far[a] = (int)(radius/h[a])/step[a]; }
		for(int c=-far[2]; c<=far[2]; c++) for(int b=-far[1]; b<=far[1]; b++) for(int a=-far[0]; a<=far[0]; a++) {
			const int x=at[0]+a*step[0], y=at[1]+b*step[1], z=at[2]+c*step[2];
			if(x<0||y<0||z<0||x>=nx||y>=ny||z>=nz) continue;
			const size_t o = r.index(x, y, z);
			if(!r.used[o]) continue;
			const float dx=a*step[0]*h[0], dy=b*step[1]*h[1], dz=c*step[2]*h[2];
			float w = 1-std::sqrt(dx*dx+dy*dy+dz*dz)/radius;
			if(surface) w *= std::max(dot(outwards[q], outwards[o]), 0.0f);
			if(!(w>0)) continue;
			for(int s=0; s<6; s++) m.s[s] += w*stress[6*o+s];
			m.W += w*weight[o];
			if(infill_) { for(int s=0; s<6; s++) m.in[s] += w*stress_in[6*o+s]; m.Wi += w*weight_in[o]; }
		}
		if(m.W>0) for(double& s : m.s) s /= m.W;
		if(m.Wi>0) for(double& s : m.in) s /= m.Wi;
		return m;
	};
	#pragma omp parallel for schedule(dynamic, 512)
	for(size_t q=0; q<number_.size(); q++) if(r.used[q]) {
		int at[3];
		place_of(q, at);
		float t=0, highest=0;
		for(int c=std::max(at[2]-1, 0); c<=std::min(at[2]+1, nz-1); c++) for(int b=std::max(at[1]-1, 0); b<=std::min(at[1]+1, ny-1); b++) for(int a=std::max(at[0]-1, 0); a<=std::min(at[0]+1, nx-1); a++) highest = std::max(highest, (pockets_ ? nodes : raw)[r.index(a, b, c)]);
		if(highest<0.15f*highest_) { r.usage[q] = nodes[q]; continue; } // never the weakest: not worth the time
		for(int c=at[2]-2; c<=at[2]+1; c++) for(int b=at[1]-2; b<=at[1]+1; b++) for(int a=at[0]-2; a<=at[0]+1; a++) if(a>=0&&b>=0&&c>=0&&a<n[0]&&b<n[1]&&c<n[2]) { const size_t o = a+b*sy+c*sz; if(r.solid[o]) t = std::max(t, thick[o]); }
		const float ball = std::min(reach, 0.5f*t);
		Mean m;
		if(ball<1.9f*block) { // too thin: the difference below would mostly be noise
			const bool surface = dot(outwards[q], outwards[q])>0.5f;
			m = average(q, surface ? reach : 1.01f*block, surface);
		} else {
			m = average(q, ball, false);
			const Mean wide = average(q, 2*ball, false);
			for(int s=0; s<6; s++) { m.s[s] = 2*m.s[s]-wide.s[s]; m.in[s] = 2*m.in[s]-wide.in[s]; }
		}
		uint8_t split;
		const float u = usage_from(m.s, m.in, m.W, m.Wi, split);
		r.usage[q] = std::min(u, highest); // next to a peak the difference can overshoot, and in pockets single crumbs of plastic have far too much load
		layers[q] = split;
	}
	at_stage(FINDING, 0.6f);
	// ---- sharp inner corners. With blocks too coarse for the spot: what theory says about how the stress grows from there on
	const float zone = std::max(2.5f*block, 2*R); // around a corner
	const SharpCorners corners(mesh, part.mm, line, zone);
	if(!mat.printed) {
		#pragma omp parallel for schedule(dynamic, 512)
		for(size_t q=0; q<number_.size(); q++) if(r.used[q]) {
			int at[3];
			place_of(q, at);
			float far=zone, near=0;
			if(nodes[q]>0.2f*highest_&&corners.at(r.node(at[0], at[1], at[2]), zone, far)>0) near = std::clamp(2-2*far/zone, 0.0f, 1.0f);
			r.usage[q] = near*r.usage[q]+(1-near)*nodes[q];
		}
	}
	float top = 0;
	for(size_t q=0; q<number_.size(); q++) if(r.used[q]&&!skip[q]) top = std::max(top, r.usage[q]);
	if(r.coarse) {
		#pragma omp parallel for schedule(dynamic, 512)
		for(size_t q=0; q<number_.size(); q++) if(r.used[q]&&r.used[q]<8&&r.usage[q]>0.3f*top) {
			int at[3];
			place_of(q, at);
			float far;
			const float turn = corners.at(r.node(at[0], at[1], at[2]), reach, far);
			if(turn>0) r.usage[q] *= std::pow(reach/R, corner_power(turn)*std::clamp(2-2*far/reach, 0.0f, 1.0f));
		}
	}
	for(const Vec3& m : r.move) r.bend = std::max(r.bend, length(m));
	for(const auto& k : springs_) r.give = std::max(r.give, length(r.move[where_[k.node]]));
	const float apart = 0.12f*part.mm;
	for(int s=0; s<3; s++) {
		size_t best = SIZE_MAX;
		for(size_t q=0; q<number_.size(); q++) {
			if(!r.used[q]||skip[q]||(best!=SIZE_MAX&&r.usage[q]<=r.usage[best])) continue;
			const Vec3 p = r.node((int)(q%nx), (int)(q/nx%ny), (int)(q/((size_t)nx*ny)));
			bool far = true;
			for(const WeakSpot& w : r.weak) far = far&&length(w.p-p)>apart;
			if(far) best = q;
		}
		if(best==SIZE_MAX||(s&&r.usage[best]<0.5f*r.weak[0].usage)) break;
		// a real second spot, not the flank of the first one: nothing around it is higher
		const int i=(int)(best%nx), j=(int)(best/nx%ny), k=(int)(best/((size_t)nx*ny));
		bool peak = true;
		for(int c=-2; c<=2; c++) for(int b=-2; b<=2; b++) for(int a=-2; a<=2; a++) {
			const int x=i+a, y=j+b, z=k+c;
			if(x>=0&&y>=0&&z>=0&&x<nx&&y<ny&&z<nz&&r.used[r.index(x, y, z)]&&!skip[r.index(x, y, z)]&&r.usage[r.index(x, y, z)]>r.usage[best]) peak = false;
		}
		if(s&&!peak) break;
		r.weak.push_back({r.node(i, j, k), r.usage[best], (bool)layers[best]});
	}
	if(!r.weak.empty()) { // is it a peak that reality hasn't, or only with a perfectly sharp corner?
		auto kind = [&](size_t q) {
			int at[3];
			place_of(q, at);
			float far;
			if(corners.at(r.node(at[0], at[1], at[2]), zone, far)>0) return PEAK_CORNER;
			const float border = keep_off+zone;
			const int far_x=(int)(border/h[0]), far_y=(int)(border/h[1]), far_z=(int)(border/h[2]);
			for(int c=std::max(at[2]-far_z, 0); c<=std::min(at[2]+far_z, nz-1); c++) for(int b=std::max(at[1]-far_y, 0); b<=std::min(at[1]+far_y, ny-1); b++) for(int a=std::max(at[0]-far_x, 0); a<=std::min(at[0]+far_x, nx-1); a++) {
				const size_t o = r.index(a, b, c);
				if(!r.used[o]||!(held_[o]>HELD_SOFTLY||near_load[o])) continue;
				const float dx=(a-at[0])*h[0], dy=(b-at[1])*h[1], dz=(c-at[2])*h[2];
				if(dx*dx+dy*dy+dz*dz<=border*border) return near_load[o] ? PEAK_FORCE : held_[o]==HELD_IN_HOLE ? PEAK_HOLE : PEAK_ANCHOR;
			}
			return PEAK_REAL;
		};
		const Vec3 w = r.weak[0].p;
		const Peak first = kind(r.index((int)std::lround(w.x/h[0]+0.5f*n[0]), (int)std::lround(w.y/h[1]+0.5f*n[1]), (int)std::lround(w.z/h[2]+0.5f*n[2])));
		if(first!=PEAK_REAL) {
			vector<size_t> list; // the most loaded first
			for(size_t q=0; q<number_.size(); q++) if(r.used[q]&&!skip[q]&&r.usage[q]>0.1f*r.weak[0].usage) list.push_back(q);
			std::sort(list.begin(), list.end(), [&](size_t a, size_t b) { return r.usage[a]!=r.usage[b] ? r.usage[a]>r.usage[b] : a<b; });
			for(size_t from=0; from<list.size()&&!(r.away.usage>0); from+=2048) {
				const int count = (int)std::min(list.size()-from, (size_t)2048);
				int found = count;
				#pragma omp parallel for schedule(dynamic, 16) reduction(min:found)
				for(int l=0; l<count; l++) if(l<found&&kind(list[from+l])==PEAK_REAL) found = std::min(found, l);
				if(found==count) continue;
				const size_t q = list[from+found];
				int at[3];
				place_of(q, at);
				r.away = {r.node(at[0], at[1], at[2]), r.usage[q], (bool)layers[q]};
			}
			if(r.away.usage>0.85f*r.weak[0].usage) r.away = {}; // hardly less: it isn't only that spot
			else r.peak = first;
		}
	}
	if(r.weak.empty()) return fail("The part is too small for its anchors and forces. Make them smaller, or raise the detail.");
	{ // thickness at the weakest spot
		const Vec3 p = r.weak[0].p;
		const int i=(int)std::lround(p.x/r.cell.x+0.5f*n[0]), j=(int)std::lround(p.y/r.cell.y+0.5f*n[1]), k=(int)std::lround(p.z/r.cell.z+0.5f*n[2]);
		int thinnest = 1<<30;
		for(int c=0; c<8; c++) {
			const int at[3]={i-cx[c], j-cy[c], k-cz[c]};
			if(at[0]<0||at[1]<0||at[2]<0||at[0]>=n[0]||at[1]>=n[1]||at[2]>=n[2]||!r.solid[at[0]+at[1]*sy+at[2]*sz]) continue;
			for(int a=0; a<3; a++) {
				int run = 1;
				for(int side : {-1, 1}) for(int q[3]={at[0], at[1], at[2]};;) { q[a] += side; if(q[a]<0||q[a]>=n[a]||!r.solid[q[0]+q[1]*sy+q[2]*sz]) break; run++; }
				thinnest = std::min(thinnest, run);
			}
		}
		r.cells_across = (float)thinnest;
	}
	if(r.warning.empty()&&r.pockets&&r.cells_per_line<0.9f&&!(r.cells_per_pocket==0)) r.warning = text("The blocks are too coarse for single lines (%.1f per line), so the infill comes out too stiff and its first damage too late.", r.cells_per_line);
	if(r.warning.empty()&&r.cells_across<4&&!r.pockets) r.warning = text("Only %.0f cells thick at the weakest spot. Use a finer detail level to trust the number.", r.cells_across);
	if(r.pockets) { // what would fail where
		vector<std::array<float, PLACE_COUNT>> of(number_.size(), std::array<float, PLACE_COUNT>{});
		for(int k=0; k<n[2]; k++) for(int j=0; j<n[1]; j++) for(int i=0; i<n[0]; i++) {
			const size_t c = i+j*sy+k*sz;
			if(r.solid[c]) for(int a=0; a<8; a++) of[r.index(i+cx[a], j+cy[a], k+cz[a])][r.kind[c]] += part_[c];
		}
		for(size_t q=0; q<number_.size(); q++) if(r.used[q]&&!skip[q]) {
			const auto& o = of[q];
			const float all = o[0]+o[1]+o[2]+o[3];
			const int place = o[PLACE_INFILL]>0.85f*all ? PLACE_INFILL : o[PLACE_INFILL]+o[PLACE_JOINT]>0.15f*all ? PLACE_JOINT : o[PLACE_SKIN]>o[PLACE_WALL] ? PLACE_SKIN : PLACE_WALL;
			if(r.usage[q]>r.places[place].usage) r.places[place] = {r.usage[q], part.frame(r.node((int)(q%nx), (int)(q/nx%ny), (int)(q/((size_t)nx*ny)))), (bool)layers[q]};
		}
	}
	r.frame = part.frame;
	// Infill walls at 45 degrees touch only at the edges of such coarse blocks, like hinges, and seem to fold far too early
	const bool hinges = r.pockets&&r.cells_per_pocket>0&&r.cells_per_line<0.9f;
	if(part.folding&&!hinges) {
		solver_.watch = [&](bool, double) { return !watch||watch(FOLDING, solved); };
		solved = 0;
		find_folding(r, part, [&](float share) { solved = std::max(solved, std::clamp(share, 0.0f, 0.99f)); at_stage(FOLDING, solved); });
	}
	r.ok = true;
	r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
	for(WeakSpot& w : r.weak) w.p = r.frame(w.p);
	if(r.away.usage>0) r.away.p = r.frame(r.away.p);
	return r;
}

// Never perfectly straight, and softer before it breaks: the rule for steel columns in the American standard ANSI/AISC 360-16, E3. Far below the
// strength 0.877 x the ideal load, near it a gradual change. For printed plastic there is no such rule, so this is only an orientation.
float real_folding(float ideal, float damage) {
	if(!(ideal>0)) return 0;
	if(!(damage>0)||ideal<damage/2.25f) return 0.877f*ideal;
	return std::pow(0.658f, damage/ideal)*damage;
}
static const float fold_matters = 0.85f; // of the first damage: folding is named as the cause below this. Above it the ideal load is more than about 2.6 x the first damage

std::shared_ptr<Result> Result::folded(float mm) const {
	if(fold.empty()) return nullptr;
	auto r = std::make_shared<Result>(*this);
	for(size_t q=0; q<fold.size(); q++) { r->move[q] = mm*fold[q]; r->usage[q] = length(fold[q]); }
	r->bend = mm;
	r->weak.assign(1, {fold_at, 1, false});
	return r;
}

// A pushed part is held straight only by its stiffness K. Loads weaken that by the "geometric stiffness" G, which comes from the stress of
// the normal result: every fiber under pressure wants to turn sideways. It folds at the smallest factor f > 0 with (K + f G) shape = 0.
// So we look for the largest 1/f with -G shape = 1/f K shape: always the best shape among a growing number of tries, each new one from
// what is still wrong with the best (Davidson's method). The solver for K only has to be rough for that, so a try is cheap.
void Analysis::find_folding(Result& r, const Part& part, const std::function<void(float)>& at) {
	const auto start = std::chrono::steady_clock::now();
	const int* const n = r.n;
	const size_t sy=n[0], sz=(size_t)n[0]*n[1], free=where_.size(), N=3*free;
	const double H[3]={r.cell.x, r.cell.y, r.cell.z};
	const Element e(part.material, across_layers(part), H);
	const double whole_from[3]={0, 0, 0}, whole_to[3]={1, 1, 1}, gauss=0.5/std::sqrt(3.0);
	struct Places { double slope[8][8][3], mix[8][8], volume; }; // at 8 places of the material: slope of what every node does, share of the 8 corners
	auto places = [&](const double from[3], const double to[3]) {
		Places p;
		p.volume = H[0]*H[1]*H[2]/8;
		for(int a=0; a<3; a++) p.volume *= to[a]-from[a];
		for(int q=0; q<8; q++) {
			const double b[3] = {0.5+(cx[q] ? gauss : -gauss), 0.5+(cy[q] ? gauss : -gauss), 0.5+(cz[q] ? gauss : -gauss)};
			const double x=from[0]+b[0]*(to[0]-from[0]), y=from[1]+b[1]*(to[1]-from[1]), z=from[2]+b[2]*(to[2]-from[2]);
			for(int a=0; a<8; a++) {
				const double X=cx[a] ? x : 1-x, Y=cy[a] ? y : 1-y, Z=cz[a] ? z : 1-z;
				p.slope[q][a][0]=(cx[a] ? 1 : -1)*Y*Z/H[0]; p.slope[q][a][1]=(cy[a] ? 1 : -1)*X*Z/H[1]; p.slope[q][a][2]=(cz[a] ? 1 : -1)*X*Y/H[2];
				p.mix[q][a] = (cx[a] ? b[0] : 1-b[0])*(cy[a] ? b[1] : 1-b[1])*(cz[a] ? b[2] : 1-b[2]);
			}
		}
		return p;
	};
	const Places whole = places(whole_from, whole_to);
	vector<Places> cut_places(cuts_.size());
	for(size_t c=0; c<cuts_.size(); c++) cut_places[c] = places(cuts_[c]->from, cuts_[c]->to);

	vector<size_t> list;
	vector<size_t> layer_start(n[2]+1, 0);
	for(int k=0; k<n[2]; k++) { layer_start[k] = list.size(); for(size_t c=k*sz; c<(k+1)*sz; c++) if(r.solid[c]) list.push_back(c); }
	layer_start[n[2]] = list.size();
	vector<std::array<int32_t, 8>> nodes(list.size()); // numbers of the free ones, else < 0
	vector<std::array<float, 36>> G(list.size());      // of every cell, the same for all three directions: upper half of 8 x 8
	#pragma omp parallel for schedule(static)
	for(size_t l=0; l<list.size(); l++) {
		const size_t c = list[l];
		const int i=(int)(c%sy), j=(int)(c/sy%n[1]), k=(int)(c/sz);
		double u[24];
		for(int a=0; a<8; a++) {
			const size_t q = r.index(i+cx[a], j+cy[a], k+cz[a]);
			nodes[l][a] = number_[q];
			for(int g=0; g<3; g++) u[3*a+g] = number_[q]>=0 ? x_[3*(size_t)number_[q]+g] : 0;
		}
		const int32_t pocket = pockets_ ? pockets_->number[c] : -1;
		Places own;
		double at_places[8][6];
		if(pocket>=0) { // eight places with the same middle and the same spread as its plastic
			const auto& M = pockets_->cells[pocket].m;
			const double mid[3]={M[1]/M[0], M[3]/M[0], M[9]/M[0]}, square[3]={M[2]/M[0], M[6]/M[0], M[18]/M[0]};
			double bulges[9][24], mean[6][9], S[6][24];
			pockets_->math->solve(M, nullptr, bulges, mean);
			own.volume = H[0]*H[1]*H[2]/8*M[0];
			for(int q=0; q<8; q++) {
				double b[3];
				for(int a=0; a<3; a++) b[a] = mid[a]+((a==0 ? cx : a==1 ? cy : cz)[q] ? 1 : -1)*std::sqrt(std::max(square[a]-mid[a]*mid[a], 0.0));
				pockets_->math->stretch(b, bulges, mean, S);
				for(int s=0; s<6; s++) { at_places[q][s] = 0; for(int g=0; g<24; g++) at_places[q][s] += S[s][g]*u[g]; }
				const double x=b[0]+0.5, y=b[1]+0.5, z=b[2]+0.5;
				for(int a=0; a<8; a++) {
					const double X=cx[a] ? x : 1-x, Y=cy[a] ? y : 1-y, Z=cz[a] ? z : 1-z;
					own.slope[q][a][0]=(cx[a] ? 1 : -1)*Y*Z/H[0]; own.slope[q][a][1]=(cy[a] ? 1 : -1)*X*Z/H[1]; own.slope[q][a][2]=(cz[a] ? 1 : -1)*X*Y/H[2];
				}
			}
		}
		const auto& corner = cut_[c]>=0 ? cuts_[cut_[c]]->corner : e.corner;
		const Places& p = pocket>=0 ? own : cut_[c]>=0 ? cut_places[cut_[c]] : whole;
		double stretch[8][6], sum[36]={};
		if(pocket<0) for(int a=0; a<8; a++) for(int s=0; s<6; s++) { stretch[a][s] = 0; for(int b=0; b<24; b++) stretch[a][s] += corner[a][s][b]*u[b]; }
		for(int q=0; q<8; q++) {
			double E[6]={}, S[6]={};
			if(pocket>=0) std::copy(at_places[q], at_places[q]+6, E);
			else for(int a=0; a<8; a++) for(int s=0; s<6; s++) E[s] += p.mix[q][a]*stretch[a][s];
			for(int s=0; s<6; s++) for(int t=0; t<6; t++) S[s] += (fill_[c]*e.C[s][t]+(infill_ ? sparse_[c]*infill_->cell->C[s][t] : 0))*E[t];
			for(int a=0, m=0; a<8; a++) {
				const double* g = p.slope[q][a];
				const double x=S[0]*g[0]+S[3]*g[1]+S[5]*g[2], y=S[3]*g[0]+S[1]*g[1]+S[4]*g[2], z=S[5]*g[0]+S[4]*g[1]+S[2]*g[2];
				for(int b=a; b<8; b++) sum[m++] += p.volume*(x*p.slope[q][b][0]+y*p.slope[q][b][1]+z*p.slope[q][b][2]);
			}
		}
		for(int m=0; m<36; m++) G[l][m] = (float)sum[m];
	}
	// K x and -G x, cell by cell
	auto apply = [&](const vector<float>& x, vector<float>& Kx, vector<float>& Gx) {
		vector<double> k_(N, 0), g_(N, 0);
		const bool done = solver_.product(x, Kx);
		for(int color=0; color<2; color++) {
			#pragma omp parallel for schedule(dynamic)
			for(int k=color; k<n[2]; k+=2) for(size_t l=layer_start[k]; l<layer_start[k+1]; l++) {
				const size_t c = list[l];
				const auto& K = cut_[c]>=0 ? cuts_[cut_[c]]->K : e.K;
				double u[24], ku[24], gu[24]={};
				for(int a=0; a<8; a++) for(int d=0; d<3; d++) u[3*a+d] = nodes[l][a]>=0 ? x[3*(size_t)nodes[l][a]+d] : 0;
				if(done) memset(ku, 0, sizeof(ku));
				else if(pockets_&&pockets_->number[c]>=0) {
					double k[300], M[9][24], mean[6][9];
					pockets_->math->solve(pockets_->cells[pockets_->number[c]].m, k, M, mean);
					for(int i=0; i<24; i++) { double t = 0; for(int j=0; j<24; j++) t += k[PocketMath::packed(i, j)]*u[j]; ku[i] = t; }
				} else for(int i=0; i<24; i++) { double t = 0; for(int j=0; j<24; j++) t += K[i][j]*u[j]; ku[i] = t*fill_[c]; }
				if(!done&&infill_&&sparse_[c]>0) {
					const auto& L = cut_[c]>=0 ? infill_->cuts[cut_[c]]->K : infill_->cell->K;
					for(int i=0; i<24; i++) { double t = 0; for(int j=0; j<24; j++) t += L[i][j]*u[j]; ku[i] += t*sparse_[c]; }
				}
				for(int a=0, m=0; a<8; a++) for(int b=a; b<8; b++, m++) for(int d=0; d<3; d++) { gu[3*a+d] -= G[l][m]*u[3*b+d]; if(b!=a) gu[3*b+d] -= G[l][m]*u[3*a+d]; }
				for(int a=0; a<8; a++) if(nodes[l][a]>=0) for(int d=0; d<3; d++) { const size_t f = 3*(size_t)nodes[l][a]+d; k_[f] += ku[3*a+d]; g_[f] += gu[3*a+d]; }
			}
		}
		if(!done) for(const auto& p : springs_) {
			const float* const u = &x[3*(size_t)p.node];
			double* const o = &k_[3*(size_t)p.node];
			const auto& k = p.k;
			o[0] += k[0]*u[0]+k[3]*u[1]+k[5]*u[2]; o[1] += k[3]*u[0]+k[1]*u[1]+k[4]*u[2]; o[2] += k[5]*u[0]+k[4]*u[1]+k[2]*u[2];
		}
		Kx.resize(N);
		Gx.resize(N);
		#pragma omp parallel for
		for(size_t i=0; i<N; i++) { if(!done) Kx[i] = (float)k_[i]; Gx[i] = (float)g_[i]; }
	};
	auto product = [&](const vector<float>& a, const vector<float>& b) { double s = 0; 
		#pragma omp parallel for reduction(+:s)
		for(size_t i=0; i<N; i++) s += (double)a[i]*b[i];
		return s; };

	vector<vector<float>> V, KV, GV; // tries, with v K v = 1 and v K w = 0
	vector<vector<double>> T;        // v (-G) w
	auto add = [&](const vector<double>& x) {
		double most = 0;
		for(double t : x) most = std::max(most, std::fabs(t));
		if(!(most>0)||!std::isfinite(most)) return false;
		vector<float> v(N), Kv, Gv;
		for(size_t i=0; i<N; i++) v[i] = (float)(x[i]/most);
		double before = -1;
		for(int round=0; round<3; round++) { // rounding needs a second time
			for(size_t j=0; j<V.size(); j++) {
				const float s = (float)product(v, KV[j]);
				#pragma omp parallel for
				for(size_t i=0; i<N; i++) v[i] -= s*V[j][i];
			}
			apply(v, Kv, Gv);
			const double size = product(v, Kv);
			if(!(size>0)||(before>0&&size<1e-10*before)) return false;
			before = size;
			const float s = (float)(1/std::sqrt(size));
			for(size_t i=0; i<N; i++) { v[i] *= s; Kv[i] *= s; Gv[i] *= s; }
			double left = 0;
			for(size_t j=0; j<V.size(); j++) left = std::max(left, std::fabs(product(v, KV[j])));
			if(left<1e-4) break;
		}
		for(size_t j=0; j<V.size(); j++) T[j].push_back(product(GV[j], v));
		T.push_back({});
		for(size_t j=0; j<V.size(); j++) T.back().push_back(T[j].back());
		T.back().push_back(product(v, Gv));
		V.push_back(std::move(v)); KV.push_back(std::move(Kv)); GV.push_back(std::move(Gv));
		return true;
	};
	vector<double> best_mix;
	auto best = [&](double& first, double& second) { // largest two values of the small matrix T, by turning pairs (Jacobi)
		const int m = (int)T.size();
		auto A = T;
		vector<vector<double>> Q(m, vector<double>(m, 0));
		for(int i=0; i<m; i++) Q[i][i] = 1;
		for(int sweep=0; sweep<60; sweep++) {
			double off=0, all=0;
			for(int i=0; i<m; i++) for(int j=0; j<m; j++) (i==j ? all : off) += A[i][j]*A[i][j];
			if(off<=1e-24*(all+off)) break;
			for(int p=0; p<m; p++) for(int q=p+1; q<m; q++) if(A[p][q]!=0) {
				const double t0=(A[q][q]-A[p][p])/(2*A[p][q]), t=(t0>=0 ? 1 : -1)/(std::fabs(t0)+std::sqrt(t0*t0+1)), c=1/std::sqrt(t*t+1), s=t*c;
				for(int i=0; i<m; i++) { const double a=A[i][p], b=A[i][q]; A[i][p] = c*a-s*b; A[i][q] = s*a+c*b; }
				for(int i=0; i<m; i++) { const double a=A[p][i], b=A[q][i]; A[p][i] = c*a-s*b; A[q][i] = s*a+c*b; }
				for(int i=0; i<m; i++) { const double a=Q[i][p], b=Q[i][q]; Q[i][p] = c*a-s*b; Q[i][q] = s*a+c*b; }
			}
		}
		int top = 0;
		for(int i=1; i<m; i++) if(A[i][i]>A[top][top]) top = i;
		first = A[top][top];
		second = -1e300;
		for(int i=0; i<m; i++) if(i!=top) second = std::max(second, A[i][i]);
		best_mix.resize(m);
		for(int i=0; i<m; i++) best_mix[i] = Q[i][top];
	};

	// ---- first tries: bent by forces without any order. They have a bit of every shape, so that symmetric parts can't hide one
	double error;
	int steps;
	std::minstd_rand dice(1);
	auto any = [&] { return 2.0*dice()/dice.max()-1; };
	for(int s=0; s<2; s++) {
		double way[3][10];
		for(auto& w : way) for(double& v : w) v = any();
		vector<double> b(N), x;
		for(size_t f=0; f<free; f++) {
			const size_t q = where_[f];
			const double X=2.0*(q%(n[0]+1))/n[0]-1, Y=2.0*(q/(n[0]+1)%(n[1]+1))/n[1]-1, Z=2.0*(q/((size_t)(n[0]+1)*(n[1]+1)))/n[2]-1;
			const double shape[10] = {1, X, Y, Z, X*Y, Y*Z, X*Z, X*X, Y*Y, Z*Z};
			for(int g=0; g<3; g++) { b[3*f+g] = 0.5*any(); for(int t=0; t<10; t++) b[3*f+g] += way[g][t]*shape[t]; }
		}
		at(0.05f+0.1f*s);
		solver_.solve(b, x, steps, error, 1e-2, 40);
		add(x);
	}
	if(V.empty()) return;
	const double enough = r.weak[0].usage/3; // factors above 3 x the first damage don't matter
	const int most = 40;
	double value=0, second=0, off=0;
	bool found=false, far=false;
	for(int step=0; step<most; step++) {
		best(value, second);
		vector<double> wrong(N), x;
		#pragma omp parallel for
		for(size_t i=0; i<N; i++) { double t = 0; for(size_t j=0; j<V.size(); j++) t += best_mix[j]*(GV[j][i]-value*KV[j][i]); wrong[i] = t; }
		solver_.solve(wrong, x, steps, error, 0.03, 40);
		double s = 0;
		for(size_t i=0; i<N; i++) s += wrong[i]*x[i];
		off = std::sqrt(std::max(s, 0.0)); // an exact value is at most this far away
		const double gap = std::max(value-second, off), close = off*off/gap; // how much the best one can still grow, about
		r.fold_steps = step+1;
		at(0.2f+0.75f*std::max(step/(float)most, (float)std::clamp(1-std::log(std::max(close/std::max(std::fabs(value), enough), 1e-3)/1e-3)/std::log(1e3), 0.0, 1.0)));
		if(step>=3&&value+3*off<enough) { far = true; break; } // the best one still grows a bit, but not that much
		if(step>=3&&value>0&&close<0.002*value) { found = value>=enough; far = !found; break; }
		if(!add(x)) { found = value>=enough&&close<0.05*value; far = !found&&value<enough; break; }
	}
	r.fold_checked = found||far;
	r.fold_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
	if(!found) {
		if(!r.fold_checked) r.warning += string(r.warning.empty() ? "" : " ")+"Couldn't find out if it folds sideways.";
		return;
	}
	best(value, second);
	r.folds_ideal = (float)(1/value);
	r.folds = real_folding(r.folds_ideal, r.damage());
	r.folds_first = r.folds<fold_matters*r.damage();
	r.fold.assign(number_.size(), {});
	size_t top = 0;
	float largest = 0;
	for(size_t f=0; f<free; f++) {
		double t[3]={};
		for(size_t j=0; j<best_mix.size(); j++) for(int g=0; g<3; g++) t[g] += best_mix[j]*V[j][3*f+g];
		const Vec3 m = {(float)t[0], (float)t[1], (float)t[2]};
		r.fold[where_[f]] = m;
		if(length(m)>largest) { largest = length(m); top = where_[f]; }
	}
	if(largest>0) for(Vec3& m : r.fold) m = (1/largest)*m;
	r.fold_at = r.shown((int)(top%(n[0]+1)), (int)(top/(n[0]+1)%(n[1]+1)), (int)(top/((size_t)(n[0]+1)*(n[1]+1))));
}

Stretch Analysis::stretch(const TriMesh& mesh, const Features& features, Part part, const std::function<bool(const Stretch&)>& progress, const Watch& watch) {
	Stretch out;
	auto fail = [&](const string& why) { out.error = why; out.done = true; return out; };
	part.detail = part.tear_detail;
	Result first = run(mesh, features, part, watch);
	if(first.ok&&first.pockets&&first.cells_per_pocket>0&&first.cells_per_pocket<2.5f&&part.detail<1) { part.detail = 1; first = run(mesh, features, part, watch); } // too coarse for these pockets
	if(first.cancelled) return out;
	if(!first.ok) return fail(first.error);
	out.folds = first.folds_first ? first.folds : 0;
	struct Unwatch { LinearSolver& s; ~Unwatch() { s.watch = nullptr; } } unwatch{solver_};
	solver_.watch = [&](bool, double) { return !watch||watch(SOLVING, 0); };
	key_.clear(); // the solver will hold another matrix
	const Material& mat = part.material;
	const Curve bulk_curve(mat.stiffness, mat.strength, mat.stretch), bond_curve(mat.stiffness_z, mat.strength_z, mat.stretch_z);
	const int* const n = first.n;
	const size_t cells=first.solid.size(), sy=n[0], sz=(size_t)n[0]*n[1];
	const double H[3]={first.cell.x, first.cell.y, first.cell.z};
	const Vec3 layer = across_layers(part);
	const Element e(mat, layer, H);
	double middle[6][24], SB[6][24]; // movement -> stress in the middle of a cell
	Element::strain(H, 0.5, 0.5, 0.5, middle);
	for(int i=0; i<6; i++) for(int j=0; j<24; j++) { SB[i][j] = 0; for(int k=0; k<6; k++) SB[i][j] += e.C[i][k]*middle[k][j]; }
	vector<size_t> list;
	vector<uint8_t> tough(cells, 0); // right at anchors and forces nothing breaks: the numbers there mean nothing. At forces (2) nothing gives way either: a dent isn't a broken part
	for(size_t c=0; c<cells; c++) if(first.solid[c]) {
		list.push_back(c);
		const int i=(int)(c%sy), j=(int)(c/sy%n[1]), k=(int)(c/sz);
		for(int a=0; a<8; a++) tough[c] |= skip_[first.index(i+cx[a], j+cy[a], k+cz[a])];
	}
	double pull = 0; // size of all forces
	for(const Force& f : part.forces) pull += f.newton;
	auto along = [&](const vector<double>& u) { // how far the forces move because the part itself gives. Not its springy anchors: they would hide a crack
		double s = 0;
		for(size_t i=0; i<u.size(); i++) s += u[i]*rhs_[i];
		for(const auto& p : springs_) {
			const double *v=&u[3*(size_t)p.node];
			const auto& k = p.k;
			s -= k[0]*v[0]*v[0]+k[1]*v[1]*v[1]+k[2]*v[2]*v[2]+2*(k[3]*v[0]*v[1]+k[4]*v[1]*v[2]+k[5]*v[0]*v[2]);
		}
		return s/pull;
	};
	const double springy = along(x_); // movement for 1 x the forces, as long as nothing gives
	if(!(springy>0)) return fail("The force doesn't move the part.");

	vector<float> soft(cells, 1), limit(cells, 1), share(cells, 0), fill;
	vector<uint8_t> broken(cells, 0), bond(cells, 0);
	vector<double> u = x_; // for 1 x the forces
	double load=0, weakest=0;
	size_t weakest_cell = 0;
	// A crack takes a fixed energy per area. So what counts is the stretch averaged over a fixed distance, whatever the size of the blocks
	const double reach = mat.printed ? tear_reach : 0;
	vector<float> far_x, far_y;
	struct Near { int step[3]; float share; };
	vector<Near> near;
	if(reach>std::min({H[0], H[1], H[2]})) {
		vector<std::pair<int, float>> line[3];
		for(int a=0; a<3; a++) for(int d=-20; d<=20; d++) { const double part = std::min((d+0.5)*H[a], 0.5*std::max(reach, H[a]))-std::max((d-0.5)*H[a], -0.5*std::max(reach, H[a])); if(part>1e-6*H[a]) line[a].push_back({d, (float)(part/H[a])}); }
		for(auto& i : line[0]) for(auto& j : line[1]) for(auto& k : line[2]) near.push_back({{i.first, j.first, k.first}, i.second*j.second*k.second});
		far_x.assign(cells, 0); far_y.assign(cells, 0);
	}
	auto stretch_cells = [&](double factor) { // from the movement: stretch of every cell and how soft that makes it
		#pragma omp parallel for
		for(size_t l=0; l<list.size(); l++) {
			const size_t c = list[l];
			if(broken[c]||tough[c]&2) continue;
			const int i=(int)(c%sy), j=(int)(c/sy%n[1]), k=(int)(c/sz);
			double s[6]={}, v[24]={};
			for(int a=0; a<8; a++) {
				const int32_t f = number_[first.index(i+cx[a], j+cy[a], k+cz[a])];
				if(f>=0) for(int g=0; g<3; g++) v[3*a+g] = u[3*(size_t)f+g]*factor;
			}
			if(pockets_&&pockets_->number[c]>=0) {
				const float* const B = &pockets_->middle[144*(size_t)pockets_->number[c]];
				double w[6]={};
				for(int t=0; t<6; t++) for(int g=0; g<24; g++) w[t] += B[24*t+g]*v[g];
				for(int t=0; t<6; t++) for(int g=0; g<6; g++) s[t] += e.C[t][g]*w[g];
			} else if(cut_[c]>=0) { // in the middle of what is there
				const auto& B = cuts_[cut_[c]]->middle;
				double w[6]={};
				for(int t=0; t<6; t++) for(int g=0; g<24; g++) w[t] += B[t][g]*v[g];
				for(int t=0; t<6; t++) for(int g=0; g<6; g++) s[t] += e.C[t][g]*w[g];
			} else for(int t=0; t<6; t++) for(int g=0; g<24; g++) s[t] += SB[t][g]*v[g];
			double x, y;
			if(infill_&&sparse_[c]>fill_[c]) { // mostly infill
				double w[6]={}, in[6]={};
				const auto& B = cut_[c]>=0 ? cuts_[cut_[c]]->middle : middle;
				for(int t=0; t<6; t++) for(int g=0; g<24; g++) w[t] += B[t][g]*v[g];
				for(int t=0; t<6; t++) for(int g=0; g<6; g++) in[t] += infill_->cell->C[t][g]*w[g];
				infill_->usage(in, mat, x, y);
			} else usage_of(s, mat, layer, x, y);
			const double softer = std::min(x>0 ? bulk_curve(x)/x : 1, y>0 ? bond_curve(y)/y : 1);
			soft[c] = std::min(limit[c], (float)std::max(softer, 1e-3));
			if(!near.empty()) { far_x[c] = (float)x; far_y[c] = (float)y; }
			share[c] = (float)std::max(x/bulk_curve.end, y/bond_curve.end);
			bond[c] = y/bond_curve.end>x/bulk_curve.end;
		}
		if(!near.empty()) {
			#pragma omp parallel for
			for(size_t l=0; l<list.size(); l++) {
				const size_t c = list[l];
				if(broken[c]||tough[c]) continue;
				const int at[3]={(int)(c%sy), (int)(c/sy%n[1]), (int)(c/sz)};
				double x=0, y=0, w=0;
				for(const Near& q : near) {
					const int i=at[0]+q.step[0], j=at[1]+q.step[1], k=at[2]+q.step[2];
					if(i<0||j<0||k<0||i>=n[0]||j>=n[1]||k>=n[2]) continue;
					const size_t d = i+j*sy+k*sz;
					if(!first.solid[d]||broken[d]||tough[d]) continue;
					const double v = q.share*std::max(first.solid[d]>0 ? (double)fill_[d] : 0, 1e-3);
					x += v*far_x[d]; y += v*far_y[d]; w += v;
				}
				if(!(w>0)) continue;
				x /= w; y /= w;
				share[c] = (float)std::max(x/bulk_curve.end, y/bond_curve.end);
				bond[c] = y/bond_curve.end>x/bulk_curve.end;
			}
		}
		weakest = 0;
		for(const size_t c : list) if(!broken[c]&&!tough[c]&&share[c]>weakest) { weakest = share[c]; weakest_cell = c; }
	};
	bool stopped = false;
	int effort = 0;
	auto balance = [&](double move, int rounds=8) { // finds the load that belongs to this movement
		try { for(int round=0; round<rounds&&!stopped; round++) {
			fill.assign(cells, 1.0f);
			for(const size_t c : list) fill[c] = broken[c] ? 1e-3f : soft[c];
			soft_ = fill;
			solver_.replace_fill(softened(), effort>60);
			double error;
			solver_.solve(rhs_, u, effort, error, springs_.empty() ? 1e-4 : 1e-5);
			if(!(error<1e-2)) { effort = 1000; u.clear(); if(round<rounds-1) continue; throw std::runtime_error("The stretch test didn't settle."); }
			const double before = load;
			load = move/std::max(along(u), 1e-30);
			stretch_cells(load);
			if(!progress(out)) stopped = true;
			if(round&&std::fabs(load-before)<0.01*load) break;
		} } catch(const Cancelled&) { stopped = true; }
	};
	auto record = [&](double move) {
		out.most = std::max(out.most, (float)std::min(weakest, 1.0));
		StretchStep s;
		s.move = (float)move;
		s.load = (float)load;
		if(out.steps.size()*first.used.size()<30000000) { // about 500 MB
			auto r = std::make_shared<Result>(first);
			vector<float> weight(r->used.size(), 0);
			std::fill(r->usage.begin(), r->usage.end(), 0.0f);
			r->bend = 0;
			for(size_t f=0; f<where_.size(); f++) { Vec3& m = r->move[where_[f]]; m = {(float)(load*u[3*f]), (float)(load*u[3*f+1]), (float)(load*u[3*f+2])}; }
			for(const size_t c : list) {
				if(broken[c]) r->solid[c] = 0;
				const int i=(int)(c%sy), j=(int)(c/sy%n[1]), k=(int)(c/sz);
				for(int a=0; a<8; a++) { const size_t q = r->index(i+cx[a], j+cy[a], k+cz[a]); r->usage[q] += broken[c] ? 3 : std::min(share[c], 1.0f); weight[q]++; }
			}
			for(size_t q=0; q<weight.size(); q++) if(weight[q]>0) { r->usage[q] /= weight[q]; r->bend = std::max(r->bend, length(r->move[q])); }
			const int i=(int)(weakest_cell%sy), j=(int)(weakest_cell/sy%n[1]), k=(int)(weakest_cell/sz);
			r->weak.assign(1, {0.5f*(r->shown(i, j, k)+r->shown(i+1, j+1, k+1)), (float)std::min(weakest, 1.0), (bool)bond[weakest_cell]});
			s.state = r;
		}
		out.steps.push_back(s);
	};
	out.steps.push_back({});
	double move = 0.45*springy/highest_, last_move = 0, last_weakest = 0, last_load = 0;
	bool cracked = false;
	int redone = 0;
	for(int step=0; step<70&&!stopped; step++) {
		balance(move);
		if(stopped) break;
		if(!cracked&&weakest>1.04&&redone<4) { // went too far: find the moment of the first crack
			const double t = std::clamp((1.005-last_weakest)/(weakest-last_weakest), 0.05, 0.97);
			move = last_move+t*(move-last_move);
			load = last_load;
			redone++;
			continue;
		}
		for(int round=0; round<15&&weakest>=1&&!stopped; round++) { // break what is stretched too far, which overloads what is next to it
			if(!cracked) { cracked = true; out.crack_move = (float)move; out.layers = bond[weakest_cell]; record(move); out.peak_load = std::max(out.peak_load, (float)load); }
			size_t torn[PLACE_COUNT] = {};
			for(const size_t c : list) if(!broken[c]&&!tough[c]&&share[c]>=1) { broken[c] = 1; if(first.pockets) torn[first.kind[c]]++; }
			for(int k=0; k<PLACE_COUNT; k++) if(torn[k]) { bool known = false; for(const auto& t : out.tears) known |= t.first==k; if(!known) out.tears.push_back({(Place)k, (float)load}); }
			balance(move, 3);
			if(load<0.4*out.peak_load) break;
		}
		if(stopped) break;
		record(move);
		if(load>out.peak_load) { out.peak_load = (float)load; out.peak_move = (float)move; }
		if(cracked&&out.peak_move==0) out.peak_move = out.crack_move;
		const double line = move/springy;
		if(out.give_load==0&&load<0.9*line&&!cracked) { out.give_load = (float)load; out.give_move = (float)move; }
		if(cracked&&load<0.5*out.peak_load) { out.snapped = true; break; }
		if(cracked&&move>2*std::max(out.peak_move, out.crack_move)) break; // it only tears on slowly: the highest load is long over
		for(const size_t c : list) limit[c] = soft[c]; // what has given way stays soft
		if(!progress(out)) { stopped = true; break; }
		const Result* s = out.steps.back().state.get();
		if((s ? s->bend : move)>0.35f*part.mm) break; // folded: this calculation is only right for much less
		last_move = move;
		last_weakest = weakest;
		last_load = load;
		const size_t e = out.steps.size();
		const bool flat = e>2&&std::fabs(out.steps[e-1].load-out.steps[e-2].load)<0.015f*out.peak_load; // it just stretches
		move *= cracked ? 1.06 : flat ? 1.5 : 1.25;
	}
	out.done = !stopped;
	return out;
}
