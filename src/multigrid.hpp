#pragma once
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

// Solves the equations of a grid of equal cells without ever building their matrix: every cell only knows how full it is and which
// element matrix it has. That needs about 1/30 of the memory of a matrix.
// The helper that makes it converge (multigrid with smoothed aggregation, Vanek 1996) joins blocks of 3 x 3 x 3 nodes to one rigid body with
// 3 movements and 3 rotations. Thin walls can bend with rigid bodies, and nodes of the same block whose cells don't hang together by whole faces
// (two walls with a gap, or a hinge) become separate bodies, so hollow parts work as well. The helper has 32 bit, the solver around it 64 bit.
struct Blocks {
	int n[3] = {0, 0, 0};             // cells
	double cell[3] = {1, 1, 1};       // mm
	const uint8_t* solid = nullptr;   // per cell, x fastest
	const float* fill = nullptr;      // per cell: times the element matrix
	const int32_t* cut = nullptr;     // per cell: which of "cuts", or -1: "whole"
	const int32_t* number = nullptr;  // per node, (n[0]+1)*(n[1]+1)*(n[2]+1): 0.. those that can move (3 rows each), in the order of the nodes; -1 anchored, -2 unused
	size_t free = 0;                  // nodes that can move
	const double* whole = nullptr;    // 24 x 24, node by node, nodes with x fastest
	std::vector<const double*> cuts;
	// For cells that are all different, because the plastic inside of them has any shape: false if this isn't one of them, else also its element matrix.
	// Called once per solid cell, by several threads. It has to be symmetric, and moving or turning the cell must not cost anything. Needs about 700 bytes per cell
	std::function<bool(size_t cell, double K[24][24])> own;
	struct Spring { int32_t node; std::array<double, 6> k; }; // pulls a node that can move back to where it was: its number, and N/mm as xx yy zz xy yz xz
	std::vector<Spring> springs; // at most one per node
};
class Multigrid {
public:
	std::function<bool(bool preparing, double value)> watch; // like LinearSolver::watch
	Multigrid();
	~Multigrid();
	void prepare(const Blocks& blocks, bool gpu); // copies what it needs. Throws std::exception
	void refill(const float* fill); // other fills, same cells
	void solve(const std::vector<double>& rhs, std::vector<double>& x, int& iterations, double& error, double wanted, int most); // starts from x if it has the right size
	void product(const std::vector<float>& x, std::vector<float>& y) const; // y = matrix x, on the processor
	bool ready() const;
	bool on_gpu() const;
	std::string device() const;
	size_t bytes() const; // memory in use while solving, on the device
	void clear();
private:
	struct Gpu;
	struct Impl;
	std::unique_ptr<Impl> impl_;
};
