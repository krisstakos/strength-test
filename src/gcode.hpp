#pragma once
#include "mesh.hpp"
#include <cstdint>
#include <string>
#include <vector>

// A sliced print: every line of plastic that ends up in the part, in mm as in the file, z up.
struct Bead {
	enum Kind : uint8_t { OUTER_WALL, INNER_WALL, SOLID, SPARSE, BRIDGE, OTHER };
	Vec3 a, b;           // middle of the line, also in height
	float width, height; // its cross-section is about width * height
	Kind kind;
};
struct GCode {
	std::vector<Bead> beads; // without skirt, brim, raft, supports, purge tower and start/end code
	std::string slicer;      // "PrusaSlicer", "OrcaSlicer", "Bambu Studio", "Cura"...; empty: unknown
	std::string filament;    // "PLA", "PETG"...; empty: unknown
	float layer = 0;         // usual layer height, mm
	float line = 0;          // usual line width, mm
	float infill = -1;       // 0..1, from the settings in the file; -1: unknown
	std::string pattern;     // of the infill, as the slicer calls it: "grid", "gyroid"...; empty: unknown
	int walls = 0;           // 0: unknown
	int layers = 0;
	std::string warning;     // empty: nothing special
};
bool is_gcode(const std::string& path);      // by its name: .gcode .gco .g .gcode.3mf .bgcode
GCode load_gcode(const std::string& path);   // throws std::runtime_error with a readable message
TriMesh gcode_mesh(const GCode& g);          // the closed outer surface of the print; the space between the infill lines counts as inside
