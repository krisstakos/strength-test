#include "gcode.hpp"
#include "lodepng.h"
#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <queue>
#include <stdexcept>
#include <unordered_map>

using std::string;
using std::vector;

static constexpr size_t MAX_TEXT = (size_t)768<<20; // bytes of G-code
static constexpr size_t MAX_BEADS = 15000000;
static constexpr float LARGEST = 3000; // mm
static const char* const TOO_MUCH = "The G-code has far more lines than fit into its size, so it is probably damaged.";
static constexpr double PI = 3.14159265358979;

static string lower(string s) {
	for(char& c : s) c = (char)tolower((unsigned char)c);
	return s;
}
static bool ends_with(const string& s, const char* end) { const size_t n = strlen(end); return s.size()>=n&&s.compare(s.size()-n, n, end)==0; }

bool is_gcode(const string& path) {
	const string s = lower(path);
	for(const char* e : {".gcode", ".gco", ".g", ".gcode.3mf", ".bgcode"}) if(ends_with(s, e)) return true;
	return false;
}

static string read_file(const string& path) {
	std::error_code error;
	if(!std::filesystem::is_regular_file(path, error)) throw std::runtime_error("Can't open the file.");
	std::ifstream f(path, std::ios::binary|std::ios::ate);
	if(!f) throw std::runtime_error("Can't open the file.");
	const std::streamoff n = f.tellg();
	if(n<=0) throw std::runtime_error("The file is empty.");
	if((size_t)n>MAX_TEXT) throw std::runtime_error("The G-code file is too large (limit: 768 MB).");
	string s((size_t)n, 0);
	f.seekg(0);
	if(!f.read(&s[0], n)) throw std::runtime_error("Can't read the file.");
	return s;
}

// ---------------------------------------------------------------- .gcode.3mf: a zip file

static uint64_t number_at(const string& d, size_t p, int bytes) { // little endian
	if(p>d.size()||d.size()-p<(size_t)bytes) throw std::runtime_error("The 3MF file is damaged or cut off.");
	uint64_t v = 0;
	for(int i=bytes; i-->0;) v = v<<8|(uint8_t)d[p+i];
	return v;
}
static string unzip_plate(const string& d, string& warning) {
	const char* const damaged = "The 3MF file is damaged or cut off.";
	size_t end = string::npos; // the directory is at the end, before an optional comment
	for(size_t p=d.size()<22 ? 0 : d.size()-22+1, stop=p>65536 ? p-65536 : 0; p-->stop;) if(memcmp(&d[p], "PK\5\6", 4)==0) { end = p; break; }
	if(end==string::npos) throw std::runtime_error(damaged);
	uint64_t count=number_at(d, end+10, 2), at=number_at(d, end+16, 4);
	if((count==0xFFFF||at==0xFFFFFFFF)&&end>=20&&memcmp(&d[end-20], "PK\6\7", 4)==0) { // zip64
		const size_t e = (size_t)number_at(d, end-20+8, 8);
		count = number_at(d, e+32, 8);
		at = number_at(d, e+48, 8);
	}
	int plates=0;
	long best = 0;
	uint64_t packed=0, size=0, start=0, method=0, crc=0, flags=0;
	for(uint64_t i=0; i<count; i++) {
		if(number_at(d, at, 4)!=0x02014b50) throw std::runtime_error(damaged);
		const size_t name=number_at(d, at+28, 2), extra=number_at(d, at+30, 2), comment=number_at(d, at+32, 2);
		number_at(d, at+46+name+extra, 0);
		const string s = lower(d.substr(at+46, name));
		if(s.compare(0, 15, "metadata/plate_")==0&&ends_with(s, ".gcode")) {
			const long n = strtol(s.c_str()+15, nullptr, 10);
			if(plates++==0||n<best) {
				best = n;
				flags = number_at(d, at+8, 2); method = number_at(d, at+10, 2); crc = number_at(d, at+16, 4);
				packed = number_at(d, at+20, 4); size = number_at(d, at+24, 4); start = number_at(d, at+42, 4);
				for(size_t x=at+46+name, stop=x+extra; x+4<=stop;) { // long sizes
					const size_t id=number_at(d, x, 2), length=number_at(d, x+2, 2);
					size_t q = x+4;
					if(id==1) for(uint64_t* v : {&size, &packed, &start}) if(*v==0xFFFFFFFF&&q+8<=x+4+length) { *v = number_at(d, q, 8); q += 8; }
					x += 4+length;
				}
			}
		}
		at += 46+name+extra+comment;
	}
	if(plates==0) throw std::runtime_error("This 3MF file contains no G-code. Slice it first, then export the sliced plate.");
	if(plates>1) warning = "The file has "+std::to_string(plates)+" plates. Only plate "+std::to_string(best)+" was loaded.";
	if(flags&1) throw std::runtime_error("The 3MF file is protected with a password.");
	if(number_at(d, start, 4)!=0x04034b50) throw std::runtime_error(damaged);
	start += 30+number_at(d, start+26, 2)+number_at(d, start+28, 2);
	if(start>d.size()||packed>d.size()-start) throw std::runtime_error(damaged);
	if(size>MAX_TEXT) throw std::runtime_error("The G-code in the 3MF file is too large (limit: 768 MB).");
	string out;
	if(method==0) out = d.substr(start, packed);
	else if(method==8) {
		LodePNGDecompressSettings settings = lodepng_default_decompress_settings;
		settings.max_output_size = size;
		unsigned char* data = nullptr;
		size_t n = 0;
		const unsigned error = lodepng_inflate(&data, &n, (const unsigned char*)d.data()+start, packed, &settings);
		if(!error&&n==size) out.assign((const char*)data, n);
		free(data);
		if(error||n!=size) throw std::runtime_error(damaged);
	} else throw std::runtime_error("The 3MF file is packed in an unknown way.");
	if(out.size()!=size||lodepng_crc32((const unsigned char*)out.data(), out.size())!=crc) throw std::runtime_error(damaged);
	return out;
}

// ---------------------------------------------------------------- reading the commands

static bool space(char c) { return c==' '||c=='\t'; }
static bool number(const char*& p, const char* end, double& v) { // no exponent: E is an axis
	const char* q = p;
	while(q<end&&space(*q)) q++;
	bool minus = false;
	if(q<end&&(*q=='-'||*q=='+')) minus = *q++=='-';
	double x=0, scale=1;
	bool digits = false;
	for(; q<end&&*q>='0'&&*q<='9'; q++) { x = 10*x+(*q-'0'); digits = true; }
	if(q<end&&*q=='.') for(q++; q<end&&*q>='0'&&*q<='9'; q++) { if(scale<1e15) { x = 10*x+(*q-'0'); scale *= 10; } digits = true; }
	if(!digits) return false;
	v = minus ? -x/scale : x/scale;
	p = q;
	return true;
}
static const char* after(const char* p, const char* end, const char* key) { // the rest if the text starts with key; key in small letters
	for(; *key; key++, p++) if(p==end||tolower((unsigned char)*p)!=*key) return nullptr;
	return p;
}

static constexpr int SKIP = -1;
static int kind_of(const string& s) { // names from many slicers, in small letters
	auto has = [&](std::initializer_list<const char*> words) { for(const char* w : words) if(s.find(w)!=string::npos) return true; return false; };
	if(has({"support", "skirt", "brim", "raft", "tower", "pillar", "shield", "custom", "wipe", "purge", "prime", "ironing"})) return SKIP;
	if(has({"bridge"})) return Bead::BRIDGE;
	if(has({"overhang", "thin wall", "single extrusion"})) return Bead::OUTER_WALL;
	if(has({"gap"})) return Bead::SOLID;
	if(has({"wall", "perimeter"})) return has({"outer", "external"})||s=="wall" ? Bead::OUTER_WALL : Bead::INNER_WALL;
	if(has({"solid", "skin", "surface", "shell"})) return Bead::SOLID;
	if(has({"fill", "sparse"})) return Bead::SPARSE;
	return Bead::OTHER;
}

struct Reader {
	GCode g;
	vector<float> push; // per bead: filament length per mm of line
	bool relative=false, relative_e=false, typed=false, raft=false, had_raft=false, volumetric=false;
	double unit=1, pos[3]={}, shift[3]={}, e=0, back=0; // back: filament that is pulled back at the moment
	int motion=-1, kind=Bead::OTHER, comments=0;
	float width=0, height=0; // from comments, 0: not given
	double filament=0, set_layer=0, wall_mm=0;
	string cura; // settings, cut into short lines

	void bead(const double* a, const double* b, double amount) {
		if(kind==SKIP||raft) return;
		if(g.beads.size()>=MAX_BEADS) throw std::runtime_error("The G-code has too many lines (limit: 15 million).");
		const float x=(float)std::hypot(b[0]-a[0], b[1]-a[1]);
		if(x<0.002f||std::fabs(b[2]-a[2])>x) return;
		g.beads.push_back({{(float)a[0], (float)a[1], (float)a[2]}, {(float)b[0], (float)b[1], (float)b[2]}, width, height, (Bead::Kind)kind});
		push.push_back((float)amount);
	}
	void move(int code, const double* v, uint32_t has) {
		auto given = [&](char c) { return (has>>(c-'A')&1)!=0; };
		auto value = [&](char c) { return v[c-'A']*unit; };
		double to[3];
		for(int k=0; k<3; k++) {
			const char c = (char)('X'+k);
			to[k] = !given(c) ? pos[k] : relative ? pos[k]+value(c) : value(c)+shift[k];
			if(!(std::fabs(to[k])<1e5)) return; // nonsense
		}
		double de = 0;
		if(given('E')&&std::fabs(value('E'))<1e9) {
			const bool r = relative||relative_e;
			de = r ? value('E') : value('E')-e;
			e = r ? e+de : value('E');
		}
		const double dx=to[0]-pos[0], dy=to[1]-pos[1];
		const bool arc = (code==2||code==3)&&(given('I')||given('J')||given('R'));
		double out = 0;
		if(de<0) { back -= de; if(back>12) back = 0; } // longer: a filament change
		else if(de>0) {
			if(dx==0&&dy==0&&!arc) back = 0;
			else { out = std::max(0.0, de-back); back = std::max(0.0, back-de); }
		}
		const double from[3] = {pos[0], pos[1], pos[2]};
		for(int k=0; k<3; k++) pos[k] = to[k];
		if(!(out>0)) return;
		const double straight = std::hypot(dx, dy);
		if(arc) {
			double i=given('I') ? value('I') : 0, j=given('J') ? value('J') : 0;
			if(given('R')&&!given('I')&&!given('J')&&straight>0) {
				const double r=value('R'), h=std::sqrt(std::max(0.0, r*r-0.25*straight*straight))/straight*((code==3)==(r>0) ? 1 : -1);
				i = 0.5*dx-h*dy; j = 0.5*dy+h*dx;
			}
			const double r0=std::hypot(i, j), r1=std::hypot(dx-i, dy-j);
			if(r0>1e-3&&r0<1e5&&std::fabs(r0-r1)<=std::max(0.1, 0.02*r0)) {
				const double a0=std::atan2(-j, -i), a1=std::atan2(dy-j, dx-i);
				double sweep = code==3 ? a1-a0 : a0-a1;
				while(sweep<=1e-9) sweep += 2*PI;
				const int n = std::clamp((int)std::ceil(sweep/(2*std::acos(1-std::min(0.01/r0, 0.5)))), 1, 720);
				double p[3]={from[0], from[1], from[2]}, q[3];
				for(int s=1; s<=n; s++) {
					const double t=(double)s/n, a=a0+(code==3 ? 1 : -1)*t*sweep, r=r0+t*(r1-r0);
					q[0] = s==n ? to[0] : from[0]+i+r*std::cos(a);
					q[1] = s==n ? to[1] : from[1]+j+r*std::sin(a);
					q[2] = from[2]+t*(to[2]-from[2]);
					bead(p, q, out/(sweep*0.5*(r0+r1)));
					std::copy(q, q+3, p);
				}
				return;
			}
		}
		if(straight>0) bead(from, to, out/straight);
	}
	void setting(const string& key, const string& text) {
		const char *p=text.c_str(), *end=p+text.size();
		double v;
		if(key=="filament_type") { if(g.filament.empty()) g.filament = text.substr(0, text.find_first_of(";,\" ")).substr(0, 40); return; }
		if(key=="fill_pattern"||key=="sparse_infill_pattern") { g.pattern = text.substr(0, text.find_first_of(";,\" ")).substr(0, 40); return; }
		if(!number(p, end, v)) return;
		if(key=="fill_density"||key=="sparse_infill_density") g.infill = (float)std::clamp(p<end&&*p=='%' ? v/100 : v>1 ? v/100 : v, 0.0, 1.0);
		else if(key=="perimeters"||key=="wall_loops") { if(v>=0&&v<1000) g.walls = (int)v; }
		else if(key=="layer_height") { if(v>0.005&&v<10) set_layer = v; }
		else if(key=="filament_diameter") { if(v>0.5&&v<10) filament = v; }
		else if(key=="use_volumetric_e") volumetric = volumetric||v>0;
	}
	void comment(const char* p, const char* end) {
		while(p<end&&space(*p)) p++;
		while(end>p&&space(end[-1])) end--;
		if(p==end) return;
		comments++;
		const char* q;
		double v;
		if((q = after(p, end, "type:"))||(q = after(p, end, "feature:"))||(q = after(p, end, "feature "))) {
			while(q<end&&space(*q)) q++;
			if(!typed) { typed = true; g.beads.clear(); push.clear(); } // that was the start code
			kind = kind_of(lower(string(q, std::min(end, q+60))));
			return;
		}
		if((q = after(p, end, "width:"))||(q = after(p, end, "line_width:"))) { if(number(q, end, v)) width = v>0.02&&v<20 ? (float)v : 0; return; }
		if((q = after(p, end, "height:"))||(q = after(p, end, "layer_height:"))) { if(number(q, end, v)) height = v>0.005&&v<10 ? (float)v : 0; return; }
		if((q = after(p, end, "layer:"))) { if(number(q, end, v)) { raft = v<0; had_raft |= raft; } return; } // Cura counts raft layers below 0
		if((q = after(p, end, "layer height:"))) { if(number(q, end, v)&&v>0.005&&v<10) set_layer = v; return; }
		if((q = after(p, end, "setting_3 "))) { if(cura.size()<4000000) cura.append(q, end); return; }
		if((q = after(p, end, "flavor:"))) { if(after(q, end, "ultigcode")) volumetric = true; return; }
		if((q = after(p, end, "basic settings:"))) { // old Cura
			const string s = lower(string(q, std::min(end, q+300)));
			auto read = [&](const char* key) { const size_t i = s.find(key); return i==string::npos ? 0.0 : strtod(s.c_str()+i+strlen(key), nullptr); };
			if((v = read("layer height:"))>0.005&&v<10) set_layer = v;
			if((v = read("walls:"))>0&&v<100) wall_mm = v;
			if(s.find("fill:")!=string::npos&&(v = read("fill:"))>=0&&v<=100) g.infill = (float)(v/100);
			return;
		}
		if(g.slicer.empty()&&(comments<60||after(p, end, "generated")||after(p, end, "cura_profile"))) {
			const string s = lower(string(p, std::min(end, p+200)));
			static const char* const names[][2] = {{"prusaslicer", "PrusaSlicer"}, {"superslicer", "SuperSlicer"}, {"orcaslicer", "OrcaSlicer"}, {"bambustudio", "Bambu Studio"},
				{"cura", "Cura"}, {"slic3r", "Slic3r"}, {"simplify3d", "Simplify3D"}, {"ideamaker", "ideaMaker"}, {"creality", "Creality Print"}, {"kisslicer", "KISSlicer"}};
			for(const auto& n : names) if(s.find(n[0])!=string::npos) { g.slicer = n[1]; break; }
		}
		const char* eq = (const char*)memchr(p, '=', std::min<size_t>(end-p, 60));
		if(eq) {
			const char* k = eq;
			while(k>p&&space(k[-1])) k--;
			for(eq++; eq<end&&(space(*eq)||*eq=='"'); eq++) {}
			setting(lower(string(p, k)), string(eq, std::min(end, eq+200)));
		}
	}
	void command(const char* p, const char* end) {
		while(p<end&&space(*p)) p++;
		if(p==end) return;
		if(*p==';') { comment(p+1, end); return; }
		double x;
		if(*p=='N'||*p=='n') { p++; if(!number(p, end, x)) return; while(p<end&&space(*p)) p++; if(p==end) return; }
		const char c = (char)toupper((unsigned char)*p);
		int code = -1;
		if(c=='G'||c=='M') {
			p++;
			if(!number(p, end, x)||x!=std::floor(x)||x<0||x>9999) return;
			code = (int)x;
			if(c=='M') { if(code!=82&&code!=83&&code!=200) return; }
			else if(code<=3) motion = code;
			else if(code!=20&&code!=21&&code!=28&&(code<90||code>92)) return;
		} else if(c=='X'||c=='Y') { // the last command goes on
			const char* q = p+1;
			if(motion<0||!number(q, end, x)) return;
			code = motion;
		} else { if(c=='T') back = 0; return; }
		double v[26];
		uint32_t has=0, bare=0; // bit per letter
		while(p<end) {
			const char w = (char)toupper((unsigned char)*p++);
			if(w==';'||w=='*') break;
			if(w=='(') { while(p<end&&*p!=')') p++; continue; }
			if(w<'A'||w>'Z') continue;
			if(number(p, end, v[w-'A'])) has |= 1u<<(w-'A'); else bare |= 1u<<(w-'A');
		}
		auto given = [&](char l) { return (has>>(l-'A')&1)!=0; };
		if(c=='M') {
			if(code==200) volumetric = given('D')&&v['D'-'A']>0;
			else relative_e = code==83;
		}
		else if(code<=3) move(code, v, has);
		else if(code==20) unit = 25.4;
		else if(code==21) unit = 1;
		else if(code==90) relative = false;
		else if(code==91) relative = true;
		else if(code==28) {
			const bool all = !((has|bare)>>('X'-'A')&7);
			for(int k=0; k<3; k++) if(all||((has|bare)>>('X'-'A'+k)&1)) pos[k] = shift[k] = 0;
		}
		else if(code==92) {
			for(int k=0; k<3; k++) if(given((char)('X'+k))) shift[k] = pos[k]-v['X'-'A'+k]*unit;
			if(given('E')||has==0) e = has==0 ? 0 : v['E'-'A']*unit;
		}
	}
	void read(const string& text) {
		const char *p=text.data(), *end=p+text.size();
		while(p<end) {
			const char* q = p;
			while(q<end&&*q!='\n'&&*q!='\r') q++;
			command(p, q);
			p = q+1;
		}
	}
	void finish();
	void drop_loose_lines();
};

static float middle(vector<std::pair<float, float>>& v) { // half of the weight (second) is below
	if(v.empty()) return 0;
	std::sort(v.begin(), v.end());
	double all=0, sum=0;
	for(const auto& x : v) all += x.second;
	for(const auto& x : v) if((sum += x.second)>=0.5*all) return x.first;
	return v.back().first;
}
static float across(const Bead& b) { return std::hypot(b.b.x-b.a.x, b.b.y-b.a.y); } // length seen from above
static float rounded(float x) { return std::round(x*1000)/1000; }

void Reader::finish() {
	vector<Bead>& beads = g.beads;
	const char* const nothing = "Nothing is printed in this G-code file. Slice the model again and export the G-code.";
	if(beads.empty()) throw std::runtime_error(nothing);
	auto say = [&](const char* s) { g.warning += (g.warning.empty() ? "" : " ")+string(s); };
	// Heights. Until here, z is that of the nozzle: the top of the line.
	vector<std::pair<float, float>> tops, list; // height of the nozzle, length printed there
	for(const Bead& b : beads) {
		if(tops.empty()||std::fabs(tops.back().first-b.b.z)>0.0005f) tops.push_back({b.b.z, 0});
		tops.back().second += across(b);
	}
	std::sort(tops.begin(), tops.end());
	size_t n = 0;
	for(size_t i=0; i<tops.size(); i++) { if(n>0&&tops[i].first-tops[n-1].first<0.004f) tops[n-1].second += tops[i].second; else tops[n++] = tops[i]; }
	tops.resize(n);
	for(size_t i=1; i<n; i++) { const float d = tops[i].first-tops[i-1].first; if(d<2) list.push_back({d, tops[i].second}); }
	float step = middle(list);
	if(step<0.03f||(set_layer>0&&step<0.5f*set_layer)) step = set_layer>0 ? (float)set_layer : n==1&&tops[0].first>0.03f&&tops[0].first<2 ? tops[0].first : 0.2f;
	if(set_layer>0&&n<3) step = (float)set_layer;
	auto height_at = [&](float z) {
		const size_t i = std::lower_bound(tops.begin(), tops.end(), std::make_pair(z-0.004f, 0.0f))-tops.begin();
		const float d = i==0||i>=n ? z : tops[i].first-tops[i-1].first;
		if(i==0) return !had_raft&&d>0.03f&&d<std::max(3*step, 0.65f) ? d : step;
		return d>0.3f*step&&d<1.7f*step ? d : step;
	};
	float last_z=1e30f, last_h=0;
	for(Bead& b : beads) if(!(b.height>0)) {
		if(b.b.z!=last_z) { last_z = b.b.z; last_h = height_at(last_z); }
		b.height = last_h;
	}
	list.clear();
	for(const Bead& b : beads) list.push_back({b.height, across(b)});
	g.layer = rounded(middle(list));
	// widths from the amount of plastic
	const bool round_sides = g.slicer=="PrusaSlicer"||g.slicer=="SuperSlicer"||g.slicer=="Slic3r"||g.slicer=="OrcaSlicer"||g.slicer=="Bambu Studio"; // they count that way
	auto compute = [&](double diameter) {
		const double area = volumetric ? 1 : PI/4*diameter*diameter;
		vector<float> w(beads.size(), 0.0f);
		for(size_t i=0; i<beads.size();) { // mean of about 1 mm, because short lines suffer from rounding in the file
			size_t k = i;
			double l=0, v=0;
			do { const double d = across(beads[k]); l += d; v += d*push[k]*area; k++; }
			while(k<beads.size()&&l<1&&beads[k].kind==beads[i].kind&&beads[k].height==beads[i].height&&beads[k].a.x==beads[k-1].b.x&&beads[k].a.y==beads[k-1].b.y);
			const float h = beads[i].height;
			for(; i<k; i++) w[i] = (float)(v/l/h+(round_sides ? h*(1-PI/4) : 0));
		}
		return w;
	};
	bool missing = false;
	for(const Bead& b : beads) missing |= !(b.width>0);
	if(missing) {
		vector<float> w = compute(filament>0 ? filament : 1.75);
		auto usual = [&]() { list.clear(); for(size_t i=0; i<beads.size(); i++) list.push_back({w[i], across(beads[i])}); return middle(list); };
		float m = usual();
		if(!(filament>0)&&!volumetric&&(m<0.19f||m<0.95f*g.layer)) {
			w = compute(2.85);
			m = usual();
			say("The lines only make sense with 2.85 mm filament, so that was assumed.");
		}
		size_t k = 0;
		for(size_t i=0; i<beads.size(); i++) {
			if(!(beads[i].width>0)) beads[i].width = std::max(w[i], 0.05f);
			if(!(beads[i].width<std::max(typed ? 3.0f : 1.5f, 5*m))) continue; // plastic pushed out to clean the nozzle
			beads[k] = beads[i];
			push[k++] = push[i];
		}
		beads.resize(k);
	}
	if(!typed) {
		drop_loose_lines();
		say("The file does not say which lines are walls, infill or supports, so this was guessed. Supports count as part of the print.");
	}
	if(beads.empty()) throw std::runtime_error(nothing);
	list.clear();
	for(const Bead& b : beads) list.push_back({b.width, across(b)});
	g.line = rounded(middle(list));
	float lo=1e30f, hi=-1e30f, last=1e30f;
	vector<int> z;
	for(Bead& b : beads) {
		if(b.b.z!=last) { last = b.b.z; z.push_back((int)std::lround(last*100)); }
		lo = std::min(lo, b.b.z); hi = std::max(hi, b.b.z);
		b.a.z -= 0.5f*b.height; b.b.z -= 0.5f*b.height;
	}
	std::sort(z.begin(), z.end());
	g.layers = 0;
	for(size_t i=0; i<z.size(); i++) if(i==0||z[i]-z[i-1]>1) g.layers++;
	const int regular = (int)std::lround((hi-lo)/std::max(g.layer, 0.005f))+1;
	if(g.layers>3*regular+3||z.size()>beads.size()/3+1000) g.layers = regular; // z climbs all the time: vase
	auto from_cura = [&](const char* key) { const size_t i = cura.find(key); return i==string::npos ? -1.0 : strtod(cura.c_str()+i+strlen(key), nullptr); };
	double v;
	if(g.infill<0&&(v = from_cura("infill_sparse_density = "))>=0&&v<=100) g.infill = (float)(v/100);
	if(g.pattern.empty()) { const size_t i = cura.find("infill_pattern = "); if(i!=string::npos) { size_t e = i+17; while(e<cura.size()&&(isalnum((unsigned char)cura[e])||cura[e]=='_')) e++; g.pattern = cura.substr(i+17, std::min<size_t>(e-i-17, 40)); } }
	if(g.walls==0&&(v = from_cura("wall_line_count = "))>0&&v<1000) g.walls = (int)v;
	if(g.walls==0&&wall_mm>0&&g.line>0) g.walls = (int)std::lround(wall_mm/g.line);
}

// Without comments: skirts and the line that cleans the nozzle are flat and touch nothing that goes higher.
void Reader::drop_loose_lines() {
	Vec3 lo=g.beads[0].a, hi=lo;
	for(const Bead& b : g.beads) for(Vec3 p : {b.a, b.b}) { lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)}; hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)}; }
	const float cell = std::max(0.7f, std::max(hi.x-lo.x, hi.y-lo.y)/4000), low = lo.z+2.5f*g.layer;
	if(hi.z<=low) return;
	const int w=(int)((hi.x-lo.x)/cell)+3, h=(int)((hi.y-lo.y)/cell)+3;
	vector<int32_t> group((size_t)w*h, 0); // 0: empty, 1: plastic, others: number of the group
	auto at = [&](Vec3 p) { return (size_t)((p.y-lo.y)/cell+1)*w+(size_t)((p.x-lo.x)/cell+1); };
	for(const Bead& b : g.beads) {
		const int n = (int)(length(b.b-b.a)/(0.5f*cell))+1;
		for(int i=0; i<=n; i++) group[at(b.a+((float)i/n)*(b.b-b.a))] = 1;
	}
	int32_t count = 2;
	vector<size_t> stack;
	for(size_t s=0; s<group.size(); s++) if(group[s]==1) {
		group[s] = count;
		stack.push_back(s);
		while(!stack.empty()) {
			const size_t p = stack.back();
			stack.pop_back();
			for(int y=-1; y<=1; y++) for(int x=-1; x<=1; x++) { // the border stays empty
				const size_t q = p+(ptrdiff_t)y*w+x;
				if(q<group.size()&&group[q]==1) { group[q] = count; stack.push_back(q); }
			}
		}
		count++;
	}
	vector<uint8_t> tall(count, 0);
	for(const Bead& b : g.beads) if(b.b.z>low) tall[group[at(b.b)]] = 1;
	g.beads.erase(std::remove_if(g.beads.begin(), g.beads.end(), [&](const Bead& b) { return !tall[group[at(b.a)]]; }), g.beads.end());
}

GCode load_gcode(const string& path) {
	string text = read_file(path);
	const char* const binary = "This is a binary G-code file. Turn off \"Supports binary G-code\" in the printer settings of PrusaSlicer (or \"Use binary G-code when the printer supports it\" in its preferences) and export it again.";
	if(text.compare(0, 4, "GCDE")==0||ends_with(lower(path), ".bgcode")) throw std::runtime_error(binary);
	Reader r;
	if(text.compare(0, 4, "PK\3\4")==0) text = unzip_plate(text, r.g.warning);
	else if(ends_with(lower(path), ".3mf")) throw std::runtime_error("The 3MF file is damaged or cut off.");
	r.read(text);
	r.finish();
	return std::move(r.g);
}

// ---------------------------------------------------------------- outer surface
// Every layer becomes a region with straight edges; the mesh is the stack of these regions, each pulled up to the
// height of its layer. Steps between two layers are closed with flat triangles.

static constexpr double UNIT = 4096; // points are whole numbers of 1/4096 mm, so that all tests are exact
struct P2 {
	int32_t x=0, y=0;
	bool operator==(P2 o) const { return x==o.x&&y==o.y; }
	bool operator!=(P2 o) const { return !(*this==o); }
	uint64_t key() const { return (uint64_t)((int64_t)x+0x80000000LL)<<32|(uint64_t)((int64_t)y+0x80000000LL); }
	bool operator<(P2 o) const { return key()<o.key(); }
};
typedef vector<P2> Loop;      // material on the left
typedef vector<Loop> Region;
static int64_t turn(P2 a, P2 b, P2 c) { return ((int64_t)b.x-a.x)*((int64_t)c.y-a.y)-((int64_t)b.y-a.y)*((int64_t)c.x-a.x); } // >0: left turn
static double distance(P2 a, P2 b) { return std::hypot((double)b.x-a.x, (double)b.y-a.y); }
static double distance(P2 p, P2 a, P2 b, double& t) { // to the line a-b; t: place along it, 0..1
	const double dx=(double)b.x-a.x, dy=(double)b.y-a.y, px=(double)p.x-a.x, py=(double)p.y-a.y, l=dx*dx+dy*dy;
	t = l>0 ? std::clamp((px*dx+py*dy)/l, 0.0, 1.0) : 0;
	return std::hypot(px-t*dx, py-t*dy);
}

// Finds lines that are close to each other.
struct LineGrid {
	double x0=0, y0=0, cell=1;
	int w=1, h=1;
	vector<uint32_t> start, items;
	LineGrid(const vector<std::pair<P2, P2>>& lines, double reach) {
		if(lines.empty()) { start.assign(2, 0); return; }
		double x1=-1e30, y1=-1e30, total=0;
		x0 = y0 = 1e30;
		for(const auto& s : lines) {
			for(P2 p : {s.first, s.second}) { x0 = std::min(x0, (double)p.x); y0 = std::min(y0, (double)p.y); x1 = std::max(x1, (double)p.x); y1 = std::max(y1, (double)p.y); }
			total += distance(s.first, s.second);
		}
		x0 -= reach+1; y0 -= reach+1; x1 += reach+1; y1 += reach+1;
		const double most = 4.0*lines.size()+16;
		cell = std::max({total/lines.size(), 2*reach, 16.0, std::sqrt((x1-x0)*(y1-y0)/most), (x1-x0)/most, (y1-y0)/most});
		w = (int)((x1-x0)/cell)+1; h = (int)((y1-y0)/cell)+1;
		start.assign((size_t)w*h+1, 0);
		for(int pass=0; pass<2; pass++) {
			for(uint32_t i=0; i<lines.size(); i++) {
				P2 a=lines[i].first, b=lines[i].second;
				if(a.y>b.y) std::swap(a, b);
				const int r0=row(a.y-reach), r1=row(b.y+reach);
				for(int r=r0; r<=r1; r++) {
					double xa=a.x, xb=b.x; // the part of the line in this row
					if(b.y!=a.y) {
						const double k=((double)b.x-a.x)/((double)b.y-a.y), ya=std::clamp(y0+r*cell-reach-1, (double)a.y, (double)b.y), yb=std::clamp(y0+(r+1)*cell+reach+1, (double)a.y, (double)b.y);
						xa = a.x+k*(ya-a.y); xb = a.x+k*(yb-a.y);
					}
					if(xa>xb) std::swap(xa, xb);
					for(int c=column(xa-reach-1); c<=column(xb+reach+1); c++) {
						const size_t q = (size_t)r*w+c;
						if(pass==0) start[q+1]++; else items[start[q]++] = i;
					}
				}
			}
			if(pass==0) { for(size_t q=0; q<(size_t)w*h; q++) start[q+1] += start[q]; items.resize(start.back()); }
			else { for(size_t q=(size_t)w*h; q>0; q--) start[q] = start[q-1]; start[0] = 0; }
		}
	}
	int column(double x) const { return std::clamp((int)std::floor((x-x0)/cell), 0, w-1); }
	int row(double y) const { return std::clamp((int)std::floor((y-y0)/cell), 0, h-1); }
	bool holds(P2 p) const { return p.x>=x0&&p.y>=y0&&p.x<=x0+w*cell&&p.y<=y0+h*cell; }
	size_t at(P2 p) const { return (size_t)row(p.y)*w+column(p.x); }
};

static void simplify(Loop& loop, double tolerance) { // leaves out points that are closer than that to the remaining outline
	const size_t n = loop.size();
	if(n<4) return;
	size_t first=0, far=0;
	for(size_t i=1; i<n; i++) if(loop[i]<loop[first]) first = i;
	std::rotate(loop.begin(), loop.begin()+first, loop.end());
	for(size_t i=1; i<n; i++) if(distance(loop[0], loop[i])>distance(loop[0], loop[far])) far = i;
	loop.push_back(loop[0]);
	vector<uint8_t> keep(n+1, 0);
	keep[0] = keep[far] = keep[n] = 1;
	vector<std::pair<size_t, size_t>> todo = {{0, far}, {far, n}};
	while(!todo.empty()) {
		const auto [a, b] = todo.back();
		todo.pop_back();
		double worst=tolerance, t;
		size_t at = 0;
		for(size_t i=a+1; i<b; i++) { const double d = distance(loop[i], loop[a], loop[b], t); if(d>worst) { worst = d; at = i; } }
		if(at) { keep[at] = 1; todo.push_back({a, at}); todo.push_back({at, b}); }
	}
	double t;
	for(size_t i : {far, (size_t)0}) { // the two starting points may be needless
		size_t before=i, behind=i;
		do before = (before+n-1)%n; while(!keep[before]);
		do behind = (behind+1)%n; while(!keep[behind]);
		if(before!=behind&&distance(loop[i], loop[before], loop[behind], t)<0.25*tolerance) keep[i] = 0;
	}
	keep[n] = keep[0];
	// Round corners must not tilt straight walls: long lines follow the straight part between their ends.
	vector<size_t> corner;
	for(size_t i=0; i<n; i++) if(keep[i]) corner.push_back(i);
	const size_t m = corner.size();
	struct Straight { bool ok=false; double x=0, y=0, dx=0, dy=0; };
	vector<Straight> wall(m);
	for(size_t i=0; i<m; i++) {
		const size_t a=corner[i], count=(corner[(i+1)%m]+n-a-1)%n+1;
		const double l = distance(loop[a], loop[(a+count)%n]);
		if(l<UNIT||count<2) continue;
		size_t longest = 0;
		for(size_t k=1; k<count; k++) if(distance(loop[(a+k)%n], loop[(a+k+1)%n])>distance(loop[(a+longest)%n], loop[(a+longest+1)%n])) longest = k;
		P2 p=loop[(a+longest)%n], q=loop[(a+longest+1)%n];
		if(distance(p, q)<0.5*l) {
			if(count<8) continue;
			p = loop[(a+count/4)%n]; q = loop[(a+count-count/4)%n];
			if(distance(p, q)<0.3*l||distance(loop[(a+count/2)%n], p, q, t)>0.002*UNIT) continue;
		}
		const auto even = [](double x) { return 4*std::round(x/4); }; // the same number in all layers
		const double d = distance(p, q);
		if(std::abs(p.x-q.x)<4) wall[i] = {true, even(0.5*((double)p.x+q.x)), 0, 0, 1};
		else if(std::abs(p.y-q.y)<4) wall[i] = {true, 0, even(0.5*((double)p.y+q.y)), 1, 0};
		else wall[i] = {true, (double)p.x, (double)p.y, ((double)q.x-p.x)/d, ((double)q.y-p.y)/d};
	}
	Loop out;
	for(size_t i=0; i<m; i++) {
		const P2 p = loop[corner[i]];
		double x=p.x, y=p.y;
		auto onto = [&](const Straight& w) { const double s = (x-w.x)*w.dx+(y-w.y)*w.dy; x = w.x+s*w.dx; y = w.y+s*w.dy; };
		const Straight &u=wall[(i+m-1)%m], &v=wall[i];
		const double k = u.dx*v.dy-u.dy*v.dx;
		if(u.ok&&v.ok&&std::fabs(k)>0.1) {
			const double s = ((v.x-u.x)*v.dy-(v.y-u.y)*v.dx)/k;
			x = u.x+s*u.dx; y = u.y+s*u.dy;
		} else if(u.ok) onto(u);
		else if(v.ok) onto(v);
		P2 r = {(int32_t)std::llround(x), (int32_t)std::llround(y)};
		if(distance(p, r)>3*tolerance+4) r = p;
		if(out.empty()||out.back()!=r) out.push_back(r);
	}
	while(out.size()>1&&out.back()==out[0]) out.pop_back();
	loop.swap(out);
}
static double area(const Loop& l) {
	double a = 0;
	for(size_t i=0; i<l.size(); i++) { const P2 p=l[i], q=l[(i+1)%l.size()]; a += 0.5*(((double)p.x-l[0].x)*((double)q.y-l[0].y)-((double)q.x-l[0].x)*((double)p.y-l[0].y)); }
	return a;
}

// Where the outline runs along that of the neighbor layer (closer than tolerance), takes over exactly the same points.
// This keeps walls flat and lets equal layers melt into one.
static void align(const Region& model, Region& region, double tolerance) {
	if(model.empty()||region.empty()) return;
	{ // straight walls first
		vector<std::pair<P2, P2>> walls;
		for(const Loop& m : model) for(size_t i=0; i<m.size(); i++) if(distance(m[i], m[(i+1)%m.size()])>UNIT) walls.push_back({m[i], m[(i+1)%m.size()]});
		const LineGrid grid(walls, tolerance);
		for(Loop& l : region) for(size_t i=0; i<l.size()&&!walls.empty(); i++) {
			P2 &a=l[i], &b=l[(i+1)%l.size()];
			if(distance(a, b)<UNIT) continue;
			bool done = false;
			for(int q=1; q<4&&!done; q++) {
				const P2 p = {(int32_t)(a.x+0.25*q*((double)b.x-a.x)), (int32_t)(a.y+0.25*q*((double)b.y-a.y))};
				if(!grid.holds(p)) continue;
				const size_t c = grid.at(p);
				for(uint32_t k=grid.start[c]; k<grid.start[c+1]&&!done; k++) {
					const P2 u=walls[grid.items[k]].first, v=walls[grid.items[k]].second;
					const double d=distance(u, v), dx=((double)v.x-u.x)/d, dy=((double)v.y-u.y)/d;
					double t;
					if(distance(p, u, v, t)>tolerance||((double)b.x-a.x)*dx+((double)b.y-a.y)*dy<0) continue;
					auto off = [&](P2 r) { return ((double)r.x-u.x)*dy-((double)r.y-u.y)*dx; };
					if(std::fabs(off(a))>tolerance||std::fabs(off(b))>tolerance) continue;
					for(P2* r : {&a, &b}) { const double o = off(*r); r->x = (int32_t)std::lround(r->x-o*dy); r->y = (int32_t)std::lround(r->y+o*dx); }
					done = true;
				}
			}
		}
	}
	vector<std::pair<P2, P2>> lines;
	vector<uint32_t> loop_of, first(region.size());
	vector<double> place;                    // of the start of each line along its loop
	vector<double> total(region.size(), 0.0);
	for(uint32_t l=0; l<region.size(); l++) {
		first[l] = (uint32_t)lines.size();
		for(size_t i=0; i<region[l].size(); i++) {
			const P2 a=region[l][i], b=region[l][(i+1)%region[l].size()];
			lines.push_back({a, b});
			loop_of.push_back(l);
			place.push_back(total[l]);
			total[l] += distance(a, b);
		}
	}
	const LineGrid grid(lines, tolerance);
	struct Match { int loop=-1; double s=0; };
	struct Part { double s, length; P2 a, b; };
	vector<vector<Part>> parts(region.size());
	vector<const Loop*> same(region.size(), nullptr);
	for(const Loop& m : model) {
		vector<Match> match(m.size());
		for(size_t i=0; i<m.size(); i++) {
			double best = tolerance;
			if(!grid.holds(m[i])) continue;
			const size_t c = grid.at(m[i]);
			for(uint32_t k=grid.start[c]; k<grid.start[c+1]; k++) {
				const uint32_t j = grid.items[k];
				double t;
				const double d = distance(m[i], lines[j].first, lines[j].second, t);
				if(d<best) { best = d; match[i] = {(int)loop_of[j], place[j]+t*distance(lines[j].first, lines[j].second)}; }
			}
		}
		double around = 0;
		size_t good = 0;
		for(size_t i=0; i<m.size(); i++) {
			const Match a=match[i], b=match[(i+1)%m.size()];
			if(a.loop<0||a.loop!=b.loop) continue;
			const int l = a.loop;
			const P2 p=m[i], q=m[(i+1)%m.size()];
			const double length = distance(p, q);
			double ds = b.s-a.s;
			if(ds<0) ds += total[l];
			if(std::fabs(ds-length)>2*tolerance+0.05*length||ds>0.7*total[l]) continue;
			bool close = true; // all points in between
			const Loop& r = region[l];
			size_t k = std::upper_bound(place.begin()+first[l], place.begin()+first[l]+r.size(), a.s)-(place.begin()+first[l]);
			for(size_t n=0; n<r.size()&&close; n++, k++) {
				double at=place[first[l]+k%r.size()]-a.s, t;
				if(at<0) at += total[l];
				if(at>=ds) break;
				close = distance(r[k%r.size()], p, q, t)<=tolerance;
			}
			if(!close) continue;
			parts[l].push_back({a.s, ds, p, q});
			around += ds;
			good++;
		}
		if(good==m.size()&&match[0].loop>=0&&std::fabs(around-total[match[0].loop])<1) same[match[0].loop] = &m;
	}
	for(size_t l=0; l<region.size(); l++) {
		if(same[l]) { region[l] = *same[l]; continue; }
		vector<Part>& list = parts[l];
		if(list.empty()) continue;
		std::sort(list.begin(), list.end(), [](const Part& a, const Part& b) { return a.s<b.s; });
		const Loop& r = region[l];
		const double s0=list[0].s, gap=1.5*tolerance;
		Loop out;
		auto add = [&](P2 p) { if(out.empty()||out.back()!=p) out.push_back(p); };
		size_t k = std::upper_bound(place.begin()+first[l], place.begin()+first[l]+r.size(), s0)-(place.begin()+first[l]);
		size_t used = 0; // own points looked at
		double end = 0;
		auto own = [&](double from, double to) { // own points between two parts
			for(; used<r.size(); used++, k++) {
				double at = place[first[l]+k%r.size()]-s0;
				if(at<0) at += total[l];
				if(at>=to) break;
				if(at>from+gap&&at<to-gap) add(r[k%r.size()]);
			}
		};
		for(const Part& p : list) {
			const double at = p.s-s0;
			if(at<end-1||at+p.length>total[l]+1) continue;
			own(end, at);
			add(p.a);
			add(p.b);
			end = at+p.length;
		}
		own(end, total[l]);
		while(out.size()>1&&out.back()==out[0]) out.pop_back();
		if(out.size()>=3) region[l].swap(out);
	}
}

// Triangles between given points that contain all given edges.
struct Triangulation {
	struct Tri { int v[3], n[3]; }; // n[i]: neighbor beyond the edge from v[i] to v[i+1], -1: none
	vector<P2> p;
	vector<Tri> t;
	vector<int> any; // a triangle at each point
	int last = 0;

	static int side(P2 a, P2 b, P2 c) { const int64_t d = turn(a, b, c); return d>0 ? 1 : d<0 ? -1 : 0; }
	static bool in_circle(P2 a, P2 b, P2 c, P2 d) {
		typedef __int128 Big;
		const int64_t ax=(int64_t)a.x-d.x, ay=(int64_t)a.y-d.y, bx=(int64_t)b.x-d.x, by=(int64_t)b.y-d.y, cx=(int64_t)c.x-d.x, cy=(int64_t)c.y-d.y;
		return (Big)(ax*ax+ay*ay)*(bx*cy-by*cx)-(Big)(bx*bx+by*by)*(ax*cy-ay*cx)+(Big)(cx*cx+cy*cy)*(ax*by-ay*bx)>0;
	}
	int edge_to(int a, int b) const { for(int i=0; i<3; i++) if(t[a].n[i]==b) return i; return -1; }
	void link(int a, int i, int b) { t[a].n[i] = b; }
	void relink(int a, int from, int to) { if(a>=0) for(int& n : t[a].n) if(n==from) { n = to; return; } }
	void flip(int a, int i) { // turns the edge i of triangle a
		const int b=t[a].n[i], j=edge_to(b, a);
		const int u=t[a].v[i], v=t[a].v[(i+1)%3], w=t[a].v[(i+2)%3], x=t[b].v[(j+2)%3];
		const int vw=t[a].n[(i+1)%3], wu=t[a].n[(i+2)%3], ux=t[b].n[(j+1)%3], xv=t[b].n[(j+2)%3];
		t[a] = {{u, x, w}, {ux, b, wu}};
		t[b] = {{x, v, w}, {xv, vw, a}};
		relink(ux, b, a);
		relink(vw, a, b);
		any[u] = any[x] = any[w] = a;
		any[v] = b;
	}
	bool build(const vector<P2>& points) { // different points
		p = points;
		const int n = (int)p.size();
		int64_t lox=INT32_MAX, loy=INT32_MAX, hix=INT32_MIN, hiy=INT32_MIN;
		for(P2 q : p) { lox = std::min<int64_t>(lox, q.x); loy = std::min<int64_t>(loy, q.y); hix = std::max<int64_t>(hix, q.x); hiy = std::max<int64_t>(hiy, q.y); }
		const int64_t d=std::max<int64_t>(std::max(hix-lox, hiy-loy), 16), mx=(lox+hix)/2, my=(loy+hiy)/2;
		p.push_back({(int32_t)(mx-8*d), (int32_t)(my-4*d)});
		p.push_back({(int32_t)(mx+8*d), (int32_t)(my-4*d)});
		p.push_back({(int32_t)mx, (int32_t)(my+8*d)});
		any.assign(p.size(), 0);
		t.assign(1, {{n, n+1, n+2}, {-1, -1, -1}});
		vector<std::pair<uint64_t, int>> order(n); // neighbors one after the other
		const int rows = std::max(1, (int)std::sqrt(n/2.0));
		for(int i=0; i<n; i++) {
			const uint64_t r=(uint64_t)((p[i].y-loy)*rows/(d+1)), x=(uint64_t)(p[i].x-lox);
			order[i] = {r<<32|(r%2 ? 0xFFFFFFFF-x : x), i};
		}
		std::sort(order.begin(), order.end());
		for(const auto& o : order) if(!insert(o.second)) return false;
		return true;
	}
	bool insert(int q) {
		int a=last, zero=-1;
		for(size_t steps=0;; steps++) {
			if(steps>4*t.size()+100) return false;
			zero = -1;
			int out = -1;
			for(int k=0; k<3&&out<0; k++) {
				const int i=(k+(int)steps)%3, s=side(p[t[a].v[i]], p[t[a].v[(i+1)%3]], p[q]);
				if(s<0) out = i; else if(s==0) zero = i;
			}
			if(out<0) break;
			a = t[a].n[out];
			if(a<0) return false;
		}
		vector<std::pair<int, int>> check; // triangle, its corner q
		if(zero<0) { // three triangles
			const Tri o = t[a];
			const int b=(int)t.size(), c=b+1;
			t.push_back({{o.v[1], o.v[2], q}, {o.n[1], c, a}});
			t.push_back({{o.v[2], o.v[0], q}, {o.n[2], a, b}});
			t[a] = {{o.v[0], o.v[1], q}, {o.n[0], b, c}};
			relink(o.n[1], a, b);
			relink(o.n[2], a, c);
			any[o.v[0]] = any[o.v[1]] = any[q] = a;
			any[o.v[2]] = b;
			check = {{a, 0}, {b, 0}, {c, 0}};
		} else { // on an edge: four
			const int b = t[a].n[zero];
			if(b<0) return false;
			const int j = edge_to(b, a);
			const int u=t[a].v[zero], v=t[a].v[(zero+1)%3], w=t[a].v[(zero+2)%3], x=t[b].v[(j+2)%3];
			const int vw=t[a].n[(zero+1)%3], wu=t[a].n[(zero+2)%3], ux=t[b].n[(j+1)%3], xv=t[b].n[(j+2)%3];
			const int c=(int)t.size(), e=c+1;
			t.push_back({{v, w, q}, {vw, a, e}});
			t.push_back({{x, v, q}, {xv, c, b}});
			t[a] = {{w, u, q}, {wu, b, c}};
			t[b] = {{u, x, q}, {ux, e, a}};
			relink(vw, a, c);
			relink(xv, b, e);
			any[u] = any[w] = any[q] = a;
			any[x] = b;
			any[v] = c;
			check = {{a, 0}, {b, 0}, {c, 0}, {e, 0}};
		}
		last = a;
		while(!check.empty()) { // the edge opposite of q
			const int c = check.back().first;
			check.pop_back();
			int i = 0;
			while(i<3&&t[c].v[(i+2)%3]!=q) i++;
			if(i==3) continue;
			const int b = t[c].n[i];
			if(b<0) continue;
			const int x = t[b].v[(edge_to(b, c)+2)%3];
			if(!in_circle(p[t[c].v[0]], p[t[c].v[1]], p[t[c].v[2]], p[x])) continue;
			flip(c, i);
			check.push_back({c, 0});
			check.push_back({b, 0});
		}
		return true;
	}
	bool force(int a, int b) { // makes a-b an edge
		int c=any[a], i=0;
		for(size_t steps=0;; steps++) { // around a
			if(steps>t.size()) return false;
			i = 0;
			while(t[c].v[i]!=a) if(++i==3) return false;
			const int u=t[c].v[(i+1)%3], v=t[c].v[(i+2)%3];
			if(u==b||v==b) return true;
			if(side(p[a], p[u], p[b])>0&&side(p[a], p[v], p[b])<0) break;
			c = t[c].n[i];
			if(c<0) return false;
		}
		std::queue<std::pair<int, int>> cut; // edges that cross a-b
		int e = (i+1)%3;
		while(true) {
			const int u=t[c].v[e], v=t[c].v[(e+1)%3], o=t[c].n[e];
			if(o<0) return false;
			cut.push({u, v});
			const int j=edge_to(o, c), w=t[o].v[(j+2)%3];
			if(w==b) break;
			const int s = side(p[a], p[b], p[w]);
			if(s==0) return false;
			c = o;
			e = s==side(p[a], p[b], p[t[o].v[j]]) ? (j+1)%3 : (j+2)%3; // w replaces the corner on its side
		}
		for(size_t steps=0; !cut.empty(); steps++) {
			if(steps>100000) return false;
			const auto [u, v] = cut.front();
			cut.pop();
			int f=any[u], k=0;
			bool found = false; // the triangle with the edge u-v
			for(int way=0; way<2&&!found; way++) {
				f = any[u];
				for(size_t s=0; s<=t.size()&&f>=0; s++) {
					k = 0;
					while(t[f].v[k]!=u) if(++k==3) return false;
					if(t[f].v[(k+1)%3]==v) { found = true; break; }
					f = way==0 ? t[f].n[(k+2)%3] : t[f].n[k];
					if(f==any[u]) break;
				}
			}
			if(!found) return false;
			const int o=t[f].n[k];
			if(o<0) return false;
			const int w=t[f].v[(k+2)%3], x=t[o].v[(edge_to(o, f)+2)%3];
			if(side(p[w], p[x], p[u])*side(p[w], p[x], p[v])>=0) { cut.push({u, v}); continue; } // can't be turned yet
			flip(f, k);
			if((w!=a||x!=b)&&(w!=b||x!=a)&&w!=a&&w!=b&&x!=a&&x!=b&&side(p[a], p[b], p[w])*side(p[a], p[b], p[x])<0) cut.push({w, x});
		}
		return true;
	}
};

struct Cap { P2 a, b, c; };
typedef std::unordered_map<uint32_t, vector<P2>> Splits; // extra points on the lines of a region; lines numbered through all loops

// The flat surfaces between a layer and the next one.
static void between(const Region& below, const Region& above, Splits& below_splits, Splits& above_splits, vector<Cap>& caps) {
	struct Line { P2 a, b; uint32_t id; int side; }; // side 1: below, -1: above
	vector<Line> all;
	for(int s : {1, -1}) {
		uint32_t id = 0;
		for(const Loop& l : s>0 ? below : above) for(size_t i=0; i<l.size(); i++) all.push_back({l[i], l[(i+1)%l.size()], id++, s});
	}
	std::sort(all.begin(), all.end(), [](const Line& a, const Line& b) { return a.a!=b.a ? a.a<b.a : a.b!=b.b ? a.b<b.b : a.side<b.side; });
	size_t n = 0; // equal lines need nothing in between
	for(size_t i=0; i<all.size();) {
		size_t e = i;
		int up=0, down=0;
		for(; e<all.size()&&all[e].a==all[i].a&&all[e].b==all[i].b; e++) (all[e].side<0 ? up : down)++;
		const int cancel = std::min(up, down);
		vector<Line> rest;
		for(size_t k=i; k<e; k++) if(all[k].side<0 ? (int)(k-i)>=cancel : (int)(k-i)-up>=cancel) rest.push_back(all[k]);
		for(const Line& l : rest) all[n++] = l;
		i = e;
	}
	all.resize(n);
	if(all.empty()) return;
	const vector<Line> whole = all;
	for(uint32_t i=0; i<all.size(); i++) all[i].id = i;
	bool clean = false;
	for(int round=0; round<12&&!clean; round++) { // cut where they cross
		vector<std::pair<P2, P2>> lines;
		for(const Line& l : all) lines.push_back({l.a, l.b});
		const LineGrid grid(lines, 3);
		vector<std::pair<uint32_t, P2>> cuts;
		bool stuck = false;
		for(size_t c=0; c+1<grid.start.size(); c++) for(uint32_t x=grid.start[c]; x<grid.start[c+1]; x++) for(uint32_t y=x+1; y<grid.start[c+1]; y++) {
			const uint32_t i=grid.items[x], j=grid.items[y];
			const P2 a=all[i].a, b=all[i].b, u=all[j].a, v=all[j].b;
			if(std::max(a.x, b.x)<std::min(u.x, v.x)||std::max(u.x, v.x)<std::min(a.x, b.x)||std::max(a.y, b.y)<std::min(u.y, v.y)||std::max(u.y, v.y)<std::min(a.y, b.y)) continue;
			const int64_t o1=turn(a, b, u), o2=turn(a, b, v), o3=turn(u, v, a), o4=turn(u, v, b);
			auto on = [](P2 p, P2 a, P2 b, int64_t o) { // almost on the line counts too: walls that differ only by rounding shall become equal
				if(p==a||p==b) return false;
				double t;
				return o==0 ? p.x>=std::min(a.x, b.x)&&p.x<=std::max(a.x, b.x)&&p.y>=std::min(a.y, b.y)&&p.y<=std::max(a.y, b.y) : distance(p, a, b, t)<3&&distance(p, a)>8&&distance(p, b)>8;
			};
			if(on(u, a, b, o1)) cuts.push_back({i, u});
			if(on(v, a, b, o2)) cuts.push_back({i, v});
			if(on(a, u, v, o3)) cuts.push_back({j, a});
			if(on(b, u, v, o4)) cuts.push_back({j, b});
			if(((o1>0&&o2<0)||(o1<0&&o2>0))&&((o3>0&&o4<0)||(o3<0&&o4>0))) {
				const double t = (double)o3/((double)o3-(double)o4);
				const P2 q = {(int32_t)std::llround(a.x+t*((double)b.x-a.x)), (int32_t)std::llround(a.y+t*((double)b.y-a.y))};
				if(q!=a&&q!=b) cuts.push_back({i, q});
				if(q!=u&&q!=v) cuts.push_back({j, q});
				stuck |= (q==a||q==b)&&(q==u||q==v);
			}
		}
		if(cuts.empty()) { clean = !stuck; break; }
		auto along = [&](const std::pair<uint32_t, P2>& c) { const Line& l = all[c.first]; return ((double)c.second.x-l.a.x)*((double)l.b.x-l.a.x)+((double)c.second.y-l.a.y)*((double)l.b.y-l.a.y); };
		std::sort(cuts.begin(), cuts.end(), [&](const auto& x, const auto& y) {
			if(x.first!=y.first) return x.first<y.first;
			const double s=along(x), t=along(y);
			return s!=t ? s<t : x.second<y.second;
		});
		vector<Line> next; // keeps the order along each original line
		size_t k = 0;
		for(uint32_t i=0; i<all.size(); i++) {
			P2 from = all[i].a;
			for(; k<cuts.size()&&cuts[k].first==i; k++) if(cuts[k].second!=from) { next.push_back({from, cuts[k].second, all[i].id, all[i].side}); from = cuts[k].second; }
			if(from!=all[i].b) next.push_back({from, all[i].b, all[i].id, all[i].side});
		}
		all.swap(next);
	}
	for(size_t i=1; i<all.size(); i++) if(all[i].id==all[i-1].id) (whole[all[i].id].side>0 ? below_splits : above_splits)[whole[all[i].id].id].push_back(all[i].a);
	// edges with the difference in layers between their left and right side
	vector<P2> points;
	for(const Line& l : all) { points.push_back(l.a); points.push_back(l.b); }
	std::sort(points.begin(), points.end());
	points.erase(std::unique(points.begin(), points.end()), points.end());
	struct Edge { uint32_t a, b; int weight; };
	auto index = [](const vector<P2>& v, P2 q) { return (uint32_t)(std::lower_bound(v.begin(), v.end(), q)-v.begin()); };
	auto merge = [](vector<Edge>& e) {
		std::sort(e.begin(), e.end(), [](const Edge& x, const Edge& y) { return x.a!=y.a ? x.a<y.a : x.b<y.b; });
		size_t n = 0;
		for(size_t i=0; i<e.size(); i++) { if(n>0&&e[n-1].a==e[i].a&&e[n-1].b==e[i].b) e[n-1].weight += e[i].weight; else e[n++] = e[i]; }
		e.resize(n);
		e.erase(std::remove_if(e.begin(), e.end(), [](const Edge& x) { return x.weight==0; }), e.end());
	};
	vector<Edge> edges;
	for(const Line& l : all) { const uint32_t a=index(points, l.a), b=index(points, l.b); if(a<b) edges.push_back({a, b, l.side}); else edges.push_back({b, a, -l.side}); }
	merge(edges);
	if(edges.empty()) return;
	vector<P2> used;
	for(const Edge& e : edges) { used.push_back(points[e.a]); used.push_back(points[e.b]); }
	std::sort(used.begin(), used.end());
	used.erase(std::unique(used.begin(), used.end()), used.end());
	for(Edge& e : edges) { e.a = index(used, points[e.a]); e.b = index(used, points[e.b]); }
	auto emit = [&](P2 a, P2 b, P2 c, int times) { for(; times>0; times--) caps.push_back({a, b, c}); for(; times<0; times++) caps.push_back({a, c, b}); };
	Triangulation net;
	bool ok = clean&&net.build(used);
	for(const Edge& e : edges) if(ok) ok = net.force((int)e.a, (int)e.b);
	vector<Cap> flat;
	if(ok) {
		std::unordered_map<uint64_t, int> weight;
		weight.reserve(2*edges.size());
		for(const Edge& e : edges) { weight[(uint64_t)e.a<<32|e.b] = e.weight; weight[(uint64_t)e.b<<32|e.a] = -e.weight; }
		constexpr int UNKNOWN = INT32_MIN;
		vector<int> level(net.t.size(), UNKNOWN);
		size_t seen = 0; // edges found, from both sides
		vector<int> stack = {net.any[used.size()]};
		level[stack[0]] = 0;
		while(!stack.empty()) {
			const int t = stack.back();
			stack.pop_back();
			for(int i=0; i<3; i++) {
				const auto w = weight.find((uint64_t)net.t[t].v[i]<<32|(uint32_t)net.t[t].v[(i+1)%3]);
				const int o=net.t[t].n[i], l=level[t]-(w==weight.end() ? 0 : w->second);
				if(w!=weight.end()) seen++;
				if(o<0) continue;
				if(level[o]==UNKNOWN) { level[o] = l; stack.push_back(o); }
				else ok = ok&&level[o]==l;
			}
		}
		ok = ok&&seen==2*edges.size();
		const size_t before = caps.size();
		if(ok) for(size_t t=0; t<net.t.size(); t++) if(level[t]!=0&&level[t]!=UNKNOWN) {
			const auto& v = net.t[t].v;
			if(std::max({v[0], v[1], v[2]})>=(int)used.size()) { ok = false; break; }
			emit(net.p[v[0]], net.p[v[1]], net.p[v[2]], level[t]);
		}
		if(!ok) caps.resize(before);
	}
	if(!ok) for(const Edge& e : edges) if(e.a!=0&&e.b!=0) emit(used[0], used[e.a], used[e.b], e.weight); // last resort: a closed but untidy fan
}

struct Layer { float bottom, top; Region region; };

// Outline of one layer on a grid: distance to the nearest line minus half its width, 0 at the edge of the plastic.
struct Grid {
	int w=0, h=0;
	float cell=1, reach=1, line=0.45f, x0=0, y0=0;
	bool any_sparse=false;
	vector<float> d;
	vector<uint8_t> kind; // of the nearest line
	static constexpr float FAR = 1e9f;

	void draw(const Bead& b, uint8_t k) {
		const float r=0.5f*b.width+reach, ax=(b.a.x-x0)/cell, ay=(b.a.y-y0)/cell, dx=(b.b.x-b.a.x)/cell, dy=(b.b.y-b.a.y)/cell;
		const float l2=dx*dx+dy*dy, l=std::sqrt(l2), R=r/cell, half=0.5f*b.width;
		const int j0=std::max(0, (int)std::ceil(std::min(ay, ay+dy)-R)), j1=std::min(h-1, (int)std::floor(std::max(ay, ay+dy)+R));
		const float ux=l>0 ? dx/l : 1, uy=l>0 ? dy/l : 0;
		for(int j=j0; j<=j1; j++) {
			const float y = j-ay;
			float lo=std::min(0.0f, dx)-R, hi=std::max(0.0f, dx)+R; // x relative to a: part of the row inside the turned rectangle
			if(std::fabs(uy)>1e-4f) { const float p=(y*ux-R)/uy, q=(y*ux+R)/uy; lo = std::max(lo, std::min(p, q)); hi = std::min(hi, std::max(p, q)); }
			if(std::fabs(ux)>1e-4f) { const float p=(-R-y*uy)/ux, q=(l+R-y*uy)/ux; lo = std::max(lo, std::min(p, q)); hi = std::min(hi, std::max(p, q)); }
			const int i0=std::max(0, (int)std::ceil(ax+lo-0.01f)), i1=std::min(w-1, (int)std::floor(ax+hi+0.01f));
			float* row = &d[(size_t)j*w];
			uint8_t* kr = &kind[(size_t)j*w];
			for(int i=i0; i<=i1; i++) {
				const float x=i-ax, t=l2>0 ? std::clamp((x*dx+y*dy)/l2, 0.0f, 1.0f) : 0, ex=x-t*dx, ey=y-t*dy;
				const float v = std::sqrt(ex*ex+ey*ey)*cell-half;
				if(v<row[i]) { row[i] = v; kr[i] = k; }
			}
		}
	}
	Region outline(const vector<uint32_t>& list, const vector<Bead>& beads, const vector<uint8_t>& kinds, Vec3 lo, float step, double tolerance) {
		cell = step;
		float bx0=1e30f, by0=1e30f, bx1=-1e30f, by1=-1e30f;
		for(const uint32_t i : list) for(Vec3 p : {beads[i].a, beads[i].b}) {
			const float r = 0.5f*beads[i].width;
			bx0 = std::min(bx0, p.x-r); by0 = std::min(by0, p.y-r); bx1 = std::max(bx1, p.x+r); by1 = std::max(by1, p.y+r);
		}
		const int ox=(int)std::floor((bx0-lo.x)/cell)-2, oy=(int)std::floor((by0-lo.y)/cell)-2; // same grid points in all layers
		x0 = lo.x+ox*cell; y0 = lo.y+oy*cell;
		w = (int)((bx1-x0)/cell)+3; h = (int)((by1-y0)/cell)+3;
		d.assign((size_t)w*h, FAR);
		kind.assign((size_t)w*h, 0);
		for(const uint32_t i : list) draw(beads[i], kinds[i]);
		fill_infill();
		return trace(ox, oy, tolerance);
	}
	void fill_infill() { // empty places that belong to the inside become plastic
		struct Run { int y, a, b; };
		vector<Run> runs;
		vector<int> group;
		auto root = [&](int i) { while(group[i]!=i) i = group[i] = group[group[i]]; return i; };
		size_t before = 0;
		for(int y=0; y<h; y++) {
			const float* row = &d[(size_t)y*w];
			const size_t from = runs.size();
			size_t p = before;
			for(int x=0; x<w;) {
				if(row[x]<=0) { x++; continue; }
				const int a = x;
				while(x<w&&row[x]>0) x++;
				const int me = (int)runs.size();
				runs.push_back({y, a, x});
				group.push_back(me);
				while(p<from&&runs[p].b<=a) p++;
				for(size_t q=p; q<from&&runs[q].a<x; q++) { const int r=root((int)q), s=root(me); if(r!=s) group[std::max(r, s)] = std::min(r, s); }
			}
			before = from;
		}
		struct Info { uint32_t next[6]={}; float deep=0; };
		std::unordered_map<int, Info> info; // which kinds of lines are around each empty place
		const int outside = root(0);
		const float close = 1.5f*cell;
		for(size_t i=0; i<runs.size(); i++) {
			const int r = root((int)i);
			if(r==outside) continue;
			Info& f = info[r];
			for(int x=runs[i].a; x<runs[i].b; x++) { const size_t q=(size_t)runs[i].y*w+x; f.deep = std::max(f.deep, d[q]); if(d[q]<close) f.next[std::min<int>(kind[q], 5)]++; }
		}
		for(size_t i=0; i<runs.size(); i++) {
			const int r = root((int)i);
			if(r==outside) continue;
			const Info& f = info[r];
			uint32_t all = 0;
			for(uint32_t n : f.next) all += n;
			bool inside;
			if(f.deep<0.5f*line) inside = true; // a small gap between lines
			else if(50*f.next[Bead::SPARSE]>all) inside = true;
			else if(2*f.next[Bead::OUTER_WALL]>all) inside = false;
			else inside = any_sparse;
			if(inside) for(int x=runs[i].a; x<runs[i].b; x++) d[(size_t)runs[i].y*w+x] = -cell;
		}
	}
	Region trace(int ox, int oy, double tolerance) const { // marching squares
		vector<std::pair<uint32_t, uint32_t>> next; // grid edges: 2*point: to the right, 2*point+1: up
		for(int y=0; y+1<h; y++) {
			const float *a=&d[(size_t)y*w], *b=a+w;
			for(int x=0; x+1<w; x++) {
				const int m = (a[x]<=0)|(a[x+1]<=0)<<1|(b[x+1]<=0)<<2|(b[x]<=0)<<3;
				if(m==0||m==15) continue;
				const uint32_t q=(uint32_t)((size_t)y*w+x), edge[4]={2*q, 2*(q+1)+1, 2*(q+(uint32_t)w), 2*q+1};
				for(int i=0; i<4; i++) if((m>>i&1)&&!(m>>((i+1)&3)&1)) { // from inside to outside: ends at the next way back in
					int j = i+1;
					while((m>>(j&3)&1)||!(m>>((j+1)&3)&1)) j++;
					next.push_back({edge[i], edge[j&3]});
				}
			}
		}
		std::sort(next.begin(), next.end());
		vector<uint8_t> done(next.size(), 0);
		Region out;
		auto point = [&](uint32_t e) {
			const uint32_t q=e/2, o=e&1 ? q+w : q+1;
			const double t=std::clamp((double)d[q]/((double)d[q]-d[o]), 0.02, 0.98), x=ox+(int)(q%w)+(e&1 ? 0 : t), y=oy+(int)(q/w)+(e&1 ? t : 0);
			return P2{(int32_t)std::lround(x*cell*UNIT), (int32_t)std::lround(y*cell*UNIT)};
		};
		for(size_t s=0; s<next.size(); s++) if(!done[s]) {
			Loop loop;
			for(size_t i=s; i<next.size()&&!done[i];) {
				done[i] = 1;
				const P2 p = point(next[i].first);
				if(loop.empty()||loop.back()!=p) loop.push_back(p);
				i = std::lower_bound(next.begin(), next.end(), std::make_pair(next[i].second, 0u))-next.begin();
			}
			simplify(loop, tolerance);
			if(loop.size()>=3&&std::fabs(area(loop))>0.05*UNIT*UNIT) out.push_back(std::move(loop));
		}
		return out;
	}
};

static vector<Layer> cut_layers(const GCode& g, const vector<uint8_t>& kinds, Vec3 lo, Vec3 hi, double tolerance) {
	const vector<Bead>& beads = g.beads;
	const float usual = g.layer>0.005f ? g.layer : 0.2f;
	// borders between the layers: the tops of all lines, and bottoms where no other line ends
	const float fine = 0.01f;
	vector<float> mark((size_t)((hi.z-lo.z)/fine)+3, -1e30f);
	auto slot = [&](float z) { return (size_t)std::clamp((z-lo.z)/fine+0.5f, 0.0f, (float)(mark.size()-1)); };
	for(const Bead& b : beads) { const float z = std::max(b.a.z, b.b.z)+0.5f*b.height; float& m = mark[slot(z)]; m = std::max(m, z); }
	vector<float> tops, borders;
	for(const float z : mark) if(z>-1e29f) { if(!tops.empty()&&z-tops.back()<0.025f) tops.back() = z; else tops.push_back(z); }
	auto hangs = [&](const Bead& b) { return b.height>1.3f*usual&&(b.kind==Bead::BRIDGE||b.width<1.15f*b.height); }; // round threads in the air
	std::fill(mark.begin(), mark.end(), -1e30f);
	for(const Bead& b : beads) if(!hangs(b)) {
		const float z = std::min(b.a.z, b.b.z)-0.5f*b.height;
		const auto i = std::lower_bound(tops.begin(), tops.end(), z);
		const float room = 0.35f*b.height;
		if((i==tops.end()||*i-z>room)&&(i==tops.begin()||z-*(i-1)>room)) mark[slot(z)] = z;
	}
	for(const float z : mark) if(z>-1e29f&&(borders.empty()||z-borders.back()>=0.025f)) borders.push_back(z);
	borders.insert(borders.end(), tops.begin(), tops.end());
	borders.push_back(lo.z);
	std::sort(borders.begin(), borders.end());
	borders.erase(std::unique(borders.begin(), borders.end()), borders.end());
	if(borders.size()>3*(size_t)((hi.z-lo.z)/usual)+20||borders.size()>20000) { // climbs all the time
		const float step = std::max({usual, 0.02f, (hi.z-lo.z)/10000});
		const int n = std::max(1, (int)std::lround((hi.z-lo.z)/step));
		borders.clear();
		for(int i=0; i<=n; i++) borders.push_back(lo.z+(hi.z-lo.z)*i/n);
	}
	const int n = (int)borders.size()-1;
	if(n<1) throw std::runtime_error("The print has no height.");
	const Vec3 size = hi-lo;
	const float line = g.line>0.02f ? g.line : 0.45f;
	double cell = std::clamp(std::max(size.x, size.y)/1200.0, 0.1, std::max(0.1, 0.4*line)); // smaller than half a line, or lines get lost
	const double plane = (double)(size.x+1)*(size.y+1);
	cell = std::max({cell, std::sqrt(plane/8e6), std::sqrt(plane*n/4e9)});
	const double reach = std::max(0.5*line, 1.5*cell)+cell;
	vector<vector<uint32_t>> lists(n);
	size_t total = 0;
	double work = 0; // grid points to look at
	for(uint32_t i=0; i<beads.size(); i++) {
		const Bead& b = beads[i];
		const float z=0.5f*(b.a.z+b.b.z), top=z+0.5f*b.height, bottom=z-0.5f*b.height;
		int k = std::clamp((int)(std::lower_bound(borders.begin(), borders.end(), top-0.02f)-borders.begin())-1, 0, n-1);
		const double points = (across(b)+b.width+2*reach)*(b.width+2*reach)/(cell*cell);
		lists[k].push_back(i);
		total++;
		work += points;
		if(!hangs(b)) for(int m=1; m<64&&k-m>=0&&total<40000000&&0.5f*(borders[k-m]+borders[k-m+1])>bottom; m++) { lists[k-m].push_back(i); total++; work += points; }
	}
	if(work>2e10) throw std::runtime_error(TOO_MUCH);
	bool any_sparse = false;
	for(const uint8_t k : kinds) any_sparse |= k==Bead::SPARSE;
	vector<Layer> layers(n);
	std::atomic<size_t> corners(0);
	#pragma omp parallel
	{
		Grid grid;
		grid.line = line;
		grid.reach = (float)reach;
		grid.any_sparse = any_sparse;
		#pragma omp for schedule(dynamic)
		for(int i=0; i<n; i++) {
			layers[i].bottom = borders[i];
			layers[i].top = borders[i+1];
			if(lists[i].empty()||corners>20000000) continue;
			layers[i].region = grid.outline(lists[i], beads, kinds, lo, (float)cell, tolerance*UNIT);
			for(const Loop& l : layers[i].region) corners += l.size();
		}
	}
	if(corners>20000000) throw std::runtime_error(TOO_MUCH);
	return layers;
}

static vector<Vec3> stack_layers(const vector<Layer>& raw, Vec3 lo, double tolerance) {
	vector<Layer> layers = raw;
	const int n = (int)layers.size();
	#pragma omp parallel for schedule(dynamic)
	for(int i=0; i<n; i++) for(Loop& l : layers[i].region) simplify(l, tolerance*UNIT);
	for(int i=2; i<n; i++) align(layers[i-1].region, layers[i].region, 2.5*tolerance*UNIT);
	// The first layer is squeezed or made smaller on purpose: small differences there mean nothing.
	if(n>1) align(layers[1].region, layers[0].region, std::max(0.25, 2.5*tolerance)*UNIT);
	vector<Splits> top(n), bottom(n);
	vector<vector<Cap>> caps(n+1); // [i]: below layer i
	const Region nothing;
	#pragma omp parallel for schedule(dynamic)
	for(int i=0; i<=n; i++) {
		Splits none;
		between(i>0 ? layers[i-1].region : nothing, i<n ? layers[i].region : nothing, i>0 ? top[i-1] : none, i<n ? bottom[i] : none, caps[i]);
	}
	vector<Vec3> v;
	auto at = [&](P2 p, float z) { return Vec3{(float)(lo.x+p.x/UNIT), (float)(lo.y+p.y/UNIT), z}; };
	for(int i=0; i<n;) {
		int e = i+1; // equal layers become one
		while(e<n&&caps[e].empty()&&layers[e].region.size()==layers[i].region.size()&&layers[e].region==layers[i].region&&top[e-1].empty()&&bottom[e].empty()) e++;
		const float z0=layers[i].bottom, z1=layers[e-1].top;
		uint32_t id = 0;
		for(size_t l=0; l<layers[i].region.size(); l++) {
			const Loop &loop=layers[i].region[l];
			for(size_t k=0; k<loop.size(); k++, id++) {
				const P2 a=loop[k], b=loop[(k+1)%loop.size()];
				const auto s=bottom[i].find(id), t=top[e-1].find(id);
				vector<P2> under={a}, over={a};
				if(s!=bottom[i].end()) under.insert(under.end(), s->second.begin(), s->second.end());
				if(t!=top[e-1].end()) over.insert(over.end(), t->second.begin(), t->second.end());
				under.push_back(b);
				over.push_back(b);
				for(size_t x=0, y=0; x+1<under.size()||y+1<over.size();) {
					if(y+1==over.size()||(x+1<under.size()&&distance(a, under[x+1])<=distance(a, over[y+1]))) { v.insert(v.end(), {at(under[x], z0), at(under[x+1], z0), at(over[y], z1)}); x++; }
					else { v.insert(v.end(), {at(under[x], z0), at(over[y+1], z1), at(over[y], z1)}); y++; }
				}
			}
		}
		i = e;
	}
	for(int i=0; i<=n; i++) {
		const float z = i<n ? layers[i].bottom : layers[n-1].top;
		for(const Cap& c : caps[i]) v.insert(v.end(), {at(c.a, z), at(c.b, z), at(c.c, z)});
	}
	return v;
}

// For files without comments: closed loops are walls, everything else is infill.
static vector<uint8_t> guess_kinds(const vector<Bead>& beads) {
	vector<uint8_t> kinds(beads.size());
	for(size_t i=0; i<beads.size();) {
		size_t e = i+1;
		float l = across(beads[i]);
		while(e<beads.size()&&beads[e].kind==beads[i].kind&&beads[e].a.x==beads[e-1].b.x&&beads[e].a.y==beads[e-1].b.y&&std::fabs(beads[e].a.z-beads[e-1].b.z)<0.01f) l += across(beads[e++]);
		const Vec3 gap = beads[e-1].b-beads[i].a;
		const bool closed = std::hypot(gap.x, gap.y)<beads[i].width&&l>6*beads[i].width;
		for(; i<e; i++) kinds[i] = beads[i].kind!=Bead::OTHER ? (uint8_t)beads[i].kind : closed ? (uint8_t)Bead::OUTER_WALL : (uint8_t)Bead::SPARSE;
	}
	return kinds;
}

TriMesh gcode_mesh(const GCode& g) {
	if(g.beads.empty()) throw std::runtime_error("Nothing is printed in this G-code file.");
	Vec3 lo={1e30f, 1e30f, 1e30f}, hi={-1e30f, -1e30f, -1e30f};
	for(const Bead& b : g.beads) for(Vec3 p : {b.a, b.b}) {
		const float r=0.5f*b.width, h=0.5f*b.height;
		if(!std::isfinite(p.x)||!std::isfinite(p.y)||!std::isfinite(p.z)||!(r>0)||!(h>0)) throw std::runtime_error("The G-code contains impossible positions.");
		lo = {std::min(lo.x, p.x-r), std::min(lo.y, p.y-r), std::min(lo.z, p.z-h)};
		hi = {std::max(hi.x, p.x+r), std::max(hi.y, p.y+r), std::max(hi.z, p.z+h)};
	}
	if(std::max({hi.x-lo.x, hi.y-lo.y, hi.z-lo.z})>LARGEST) throw std::runtime_error("The print is larger than 3 meters, so the G-code is probably damaged.");
	const vector<Layer> layers = cut_layers(g, guess_kinds(g.beads), lo, hi, 0.005);
	TriMesh mesh;
	double tolerance = 0.02;
	do {
		mesh.v = stack_layers(layers, lo, tolerance);
		tolerance *= 2;
	} while(mesh.v.size()/3>600000&&tolerance<0.2);
	if(mesh.v.empty()) throw std::runtime_error("The G-code contains only a few loose lines, not a print.");
	mesh.name = "G-code";
	mesh.normalize();
	return mesh;
}
