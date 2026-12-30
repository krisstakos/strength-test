#pragma once
#include <string>

// Infill as an even material, for when its single lines are too fine to calculate.
enum Pattern : int { PATTERN_GRID, PATTERN_TRIANGLES, PATTERN_CUBIC, PATTERN_GYROID, PATTERN_LINES, PATTERN_COUNT };
extern const char* const pattern_names[PATTERN_COUNT];
struct InfillRule { // compared with solid plastic of the same kind (1 = the same stiffness or strength)
	double E, Ez;    // stiffness along the layers (for grid and lines: along their lines) and across them
	double G, Gz;    // shear stiffness within the layers and across them, compared with the stiffness of solid plastic
	double nu, nuz;  // how much it gets thinner when pulled along (within the layers) and across the layers
	double S, Sz;    // stress that it holds when pulled along and across the layers
	double T, Tz;    // the same for shear within the layers and across them
};
InfillRule infill_rule(Pattern p, double density); // density: 0..1, as set in the slicer
double line_distance(Pattern p, double density, double width); // mm between two lines of the same direction
int find_pattern(const std::string& name); // of the setting in a slicer; -1: not known here
