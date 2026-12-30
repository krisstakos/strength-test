#pragma once
#include "mesh.hpp"
#include <cstdint>
#include <vector>

// At a sharp inner corner the calculated stress has no limit: finer blocks show ever more. What counts for the material is the average over a
// small spot, and that has a limit. This file finds those corners in the shape of the model; analysis.cpp averages.
class SharpCorners {
public:
	SharpCorners(const TriMesh& mesh, float mm, float spot, float reach); // spot: mm, a rounding clearly smaller than this counts as sharp; reach: the largest "within" for at()
	// How much the surface turns inwards near p (degrees, 0: no sharp corner within this distance). "distance": how far away it is, mm
	float at(Vec3 p, float within, float& distance) const;
private:
	std::vector<Vec3> v_;       // mm
	std::vector<Vec3> normal_;  // per triangle
	float spot_, size_;
	Vec3 lo_;
	int n_[3];
	std::vector<uint32_t> first_, list_; // triangles near every box
};
float corner_power(float degrees); // the stress grows with distance^-this towards a corner that turns inwards by this angle (Williams 1952)
