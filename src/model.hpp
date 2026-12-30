#pragma once
#include "analysis.hpp"

// The model on screen, and the same one as in its file. It is always calculated the way it is in the file:
// then turning it changes nothing, and straight walls stay straight in the grid of blocks.
struct Model {
	TriMesh mesh;
	Features features;
	std::shared_ptr<const GCode> gcode; // in the coordinates of the file
	Vec3 angles;                        // degrees about x, then y, then z
	std::shared_ptr<const Model> file;  // not turned; nullptr: this is it
	const Model& straight() const { return file ? *file : *this; }
	Mat3 turn() const { return rotation(angles.x, angles.y, angles.z); }
	Frame frame(float mm) const; // from the file to the screen; mm: longest side on screen
};
std::shared_ptr<Model> turned(std::shared_ptr<const Model> model, Vec3 angles); // from any position
Part in_file(const Part& part, const Model& model);  // the same places on the model in its file
std::vector<uint8_t> lines_outside(const GCode& g); // 1: this line can be seen from outside
Vec3 angles_of(const Mat3& m);
Mat3 rotation_between(Vec3 from, Vec3 to); // shortest
