#include "infill.hpp"
#include <algorithm>
#include <cmath>
#include <cctype>
#include <utility>

const char* const pattern_names[PATTERN_COUNT] = { "Grid", "Triangles", "Cubic", "Gyroid", "Lines" };
static const int steps = 6;
static const double densities[steps] = { 0.10, 0.15, 0.20, 0.30, 0.40, 0.50 };
// Calculated by us: one repeating piece of the pattern out of printed lines (0.45 mm wide, 0.2 mm high), stretched and sheared in all
// directions with finer and finer blocks. See VALIDATION.md.
static const double values[PATTERN_COUNT][steps][10] = { // E Ez G Gz nu nuz S Sz T Tz
	{ // grid
		{ 0.05349, 0.0975, 8e-05, 0.01876, -0.04053, 0.35, 0.05405, 0.0975, 0.001391, 0.0289 },
		{ 0.08062, 0.1447, 0.0002489, 0.02839, -0.02704, 0.35, 0.08111, 0.1447, 0.003318, 0.04343 },
		{ 0.1074, 0.19, 0.0006035, 0.038, -0.01556, 0.35, 0.1078, 0.19, 0.00573, 0.0577 },
		{ 0.1609, 0.2762, 0.002044, 0.05743, 0.009908, 0.35, 0.1604, 0.2761, 0.01329, 0.08604 },
		{ 0.2166, 0.36, 0.005063, 0.07801, 0.03478, 0.35, 0.2128, 0.36, 0.02356, 0.1148 },
		{ 0.2718, 0.4375, 0.01018, 0.09882, 0.06126, 0.35, 0.2636, 0.4375, 0.04465, 0.1432 },
	},
	{ // triangles
		{ 0.03685, 0.0975, 0.01432, 0.01877, 0.2856, 0.35, 0.0368, 0.0975, 0.03115, 0.0289 },
		{ 0.05581, 0.1444, 0.02158, 0.02836, 0.2911, 0.35, 0.0552, 0.1444, 0.04607, 0.0433 },
		{ 0.07521, 0.1901, 0.02902, 0.0381, 0.2957, 0.35, 0.0737, 0.1901, 0.05988, 0.05766 },
		{ 0.1154, 0.2775, 0.04424, 0.05801, 0.3052, 0.35, 0.111, 0.2776, 0.0812, 0.08668 },
		{ 0.157, 0.3602, 0.0602, 0.07806, 0.3103, 0.35, 0.149, 0.3603, 0.1054, 0.1158 },
		{ 0.2032, 0.4377, 0.07714, 0.09933, 0.3157, 0.35, 0.1874, 0.4377, 0.1319, 0.1438 },
	},
	{ // cubic
		{ 0.0391, 0.03335, 0.01576, 0.0203, 0.2435, 0.3326, 0.03595, 0.0498, 0.03085, 0.03704 },
		{ 0.05954, 0.05093, 0.02395, 0.03058, 0.245, 0.3331, 0.0539, 0.07349, 0.0461, 0.05485 },
		{ 0.07973, 0.06699, 0.03186, 0.03954, 0.2498, 0.3221, 0.07177, 0.09459, 0.06082, 0.06923 },
		{ 0.1231, 0.104, 0.04905, 0.05985, 0.2552, 0.3222, 0.1078, 0.1356, 0.08985, 0.103 },
		{ 0.1672, 0.1396, 0.06636, 0.078, 0.2605, 0.314, 0.1437, 0.1723, 0.1162, 0.1254 },
		{ 0.2133, 0.1798, 0.08424, 0.0965, 0.2667, 0.3111, 0.1809, 0.2056, 0.141, 0.1497 },
	},
	{ // gyroid
		{ 0.01671, 0.03434, 0.0079, 0.01203, 0.5096, 0.4023, 0.02261, 0.04082, 0.01708, 0.02394 },
		{ 0.02892, 0.05347, 0.01349, 0.01867, 0.4951, 0.3728, 0.03843, 0.06145, 0.02792, 0.03682 },
		{ 0.05289, 0.07483, 0.02409, 0.02634, 0.4141, 0.3443, 0.05849, 0.08415, 0.03905, 0.04976 },
		{ 0.07379, 0.1221, 0.03362, 0.04354, 0.4372, 0.3501, 0.08848, 0.1315, 0.06498, 0.07882 },
		{ 0.1315, 0.1843, 0.06009, 0.06649, 0.3674, 0.324, 0.1275, 0.186, 0.09255, 0.1153 },
		{ 0.1836, 0.2616, 0.08373, 0.09402, 0.3389, 0.332, 0.1679, 0.2474, 0.1264, 0.1576 },
	},
	{ // lines
		{ 0.05258, 0.011, 0.0003128, 0.0001356, 0.02271, 0.03917, 0.05028, 0.011, 0.002326, 0.002371 },
		{ 0.07888, 0.02349, 0.001044, 0.0005043, 0.03422, 0.05757, 0.07347, 0.02353, 0.00459, 0.004789 },
		{ 0.111, 0.04399, 0.002952, 0.001472, 0.04917, 0.0773, 0.1002, 0.03873, 0.009433, 0.01309 },
		{ 0.1862, 0.1087, 0.01343, 0.007499, 0.08302, 0.1212, 0.1566, 0.09308, 0.02941, 0.02339 },
		{ 0.2371, 0.1632, 0.02541, 0.01951, 0.1042, 0.1492, 0.194, 0.1367, 0.05445, 0.03969 },
		{ 0.3341, 0.2773, 0.0603, 0.05466, 0.1495, 0.1967, 0.2354, 0.2345, 0.1011, 0.07134 },
	},
};

InfillRule infill_rule(Pattern p, double density) {
	static const double solid[10] = { 1, 1, 0.5/1.35, 0.5/1.35, 0.35, 0.35, 1, 1, 0.57735, 0.57735 };
	const double d = std::clamp(density, 0.01, 1.0);
	const auto& rows = values[std::clamp((int)p, 0, PATTERN_COUNT-1)];
	int i = 0;
	while(i+1<steps&&d>densities[i+1]) i++;
	const bool last = i==steps-1;
	const double from=densities[i], to=last ? 1 : densities[i+1], t=std::log(d/from)/std::log(to/from); // below the first one the same slope goes on
	double v[10];
	for(int k=0; k<10; k++) {
		const double a=rows[i][k], b=last ? solid[k] : rows[i+1][k];
		v[k] = k==4||k==5 ? a+(b-a)*std::clamp(t, 0.0, 1.0) : a*std::pow(b/a, t);
	}
	return {v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9]};
}
double line_distance(Pattern p, double density, double width) {
	static const double directions[PATTERN_COUNT] = { 2, 3, 3, 2.4, 1 };
	return directions[std::clamp((int)p, 0, PATTERN_COUNT-1)]*width/std::clamp(density, 0.03, 1.0);
}
int find_pattern(const std::string& name) {
	std::string s;
	for(const char c : name) if(isalnum((unsigned char)c)) s += (char)tolower((unsigned char)c);
	static const std::pair<const char*, Pattern> known[] = {
		{"grid", PATTERN_GRID}, {"triangles", PATTERN_TRIANGLES}, {"stars", PATTERN_TRIANGLES}, {"trihexagon", PATTERN_TRIANGLES},
		{"cubic", PATTERN_CUBIC}, {"adaptivecubic", PATTERN_CUBIC}, {"cubicsubdiv", PATTERN_CUBIC}, {"supportcubic", PATTERN_CUBIC},
		{"gyroid", PATTERN_GYROID}, {"rectilinear", PATTERN_LINES}, {"line", PATTERN_LINES}, {"lines", PATTERN_LINES}, {"zigzag", PATTERN_LINES} };
	for(const auto& k : known) if(s==k.first) return k.second;
	return -1;
}
