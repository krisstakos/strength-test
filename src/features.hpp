#pragma once
#include "mesh.hpp"
#include <cstdint>

// Places on the model where things get attached: flat surfaces and round holes.
struct Features {
	struct Face { Vec3 normal; float area=0; }; // pointing away from the material; area in mesh units
	struct Hole { Vec3 center, axis; float radius=0; std::vector<uint32_t> wall; }; // middle; axis points out of the opening; wall: triangles
	std::vector<Face> faces;
	std::vector<int32_t> face_of; // per triangle, -1: not flat
	std::vector<Hole> holes;
	float outward = 1; // -1 if the triangles of the file are inside out
};
Features find_features(const TriMesh& mesh, float mm); // mm: length of the longest side

// A place on the surface of the model, in mm from the middle of the model.
struct Patch {
	enum Kind { SPOT, FACE, HOLE } kind = SPOT;
	Vec3 point, normal={0, 0, 1};
	float radius = 5; // SPOT only
	int mount = 0;    // anchors only: what holds it, see mounts[]
	float firm = 10;  // N/mm per mm^2, only for the last of them
};
struct Sample { Vec3 p; float weight; }; // weight: area in mm^2
struct PatchTriangle { Vec3 p[3], n; };
// Small triangles that cover the place, none longer than "step" mm. They are at most a bit larger than the place.
std::vector<PatchTriangle> cover(const TriMesh& mesh, const Features& f, float mm, const Patch& patch, float step);
int hole_at(const TriMesh& mesh, const Features& f, float mm, Vec3 point); // nearest hole, or -1
bool hit(const TriMesh& mesh, Vec3 origin, Vec3 direction, float& distance, uint32_t& triangle); // in mesh units
