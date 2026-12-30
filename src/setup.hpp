#pragma once
#include "analysis.hpp"
#include <string>

// Everything that is needed to get back to the same picture: a small text file, one "key value" per line.
struct Setup {
	Part part;
	std::string model;     // path of the 3D model, empty for an example
	std::string material;  // name, or "Custom"
	int example = 0;       // Shape, if there is no model file
	int up_axis = 0;
	Vec3 angles;           // how the model stands
	bool lines = true;     // of a G-code file: use them
	float unit_mm = 0;     // mm per unit of the model file; with it, a model file that was changed keeps its scale
	Vec3 model_center;     // in file units; with it, anchors stay in place when the model file was changed
	float rx=0, ry=0, zoom=0; // camera; zoom 0: not set
	Vec3 focus;
};
std::string write_setup(const Setup& setup);
Setup read_setup(const std::string& text); // throws std::runtime_error if this is no setup
void save_setup(const std::string& path, const Setup& setup); // replaces the file in one go; throws std::runtime_error
Setup load_setup(const std::string& path); // throws std::runtime_error

struct Settings { // of the program, the same for all models
	bool automatic = true; // calculate on every change
};
void save_settings(const std::string& path, const Settings& settings); // throws std::runtime_error
Settings load_settings(const std::string& path); // the usual ones if there is no such file
