#pragma once
#include "infill.hpp"
#include "features.hpp"
#include "gcode.hpp"
#include "linear.hpp"
#include <functional>
#include <memory>
#include <string>
#include <vector>

// Lengths in mm, forces in N, stress in MPa (= N/mm^2).
struct Material {
	const char* name;
	float stiffness, stiffness_z; // Young's modulus along the layers and across them
	float strength, strength_z;   // tensile strength
	float stretch, stretch_z;     // how much longer it gets before it breaks, 0.1 = 10 %
	float density;                // g/cm^3
	bool printed;                 // has layers
};
extern const Material materials[];
extern const int material_count;
extern const char* const material_groups[]; // 4, see group_of
int group_of(int material);
float weak_layers(const Material& m); // strength between layers of a bad print, MPa
// Stress for a stretch (0.1 = 10 %), 0 when broken. Straight up to 60 % of the strength, then rounded, then flat until it breaks:
// the data sheets only give the slope, the height and the end of this curve.
float stress_at(const Material& m, bool across_layers, float stretch);

// What an anchor is fixed to: springs all over its area. Patch::mount is the number in this list, 0 = no springs, it can't move at all.
struct Mount {
	const char* name;
	enum Kind { STIFF, BODY, LAYER, OWN } kind; // a thick piece of something; a thin layer in between; Patch::firm
	float stiffness, squeeze, thick; // MPa: Young's modulus of a body, shear modulus of a layer; Poisson's ratio; mm
	const char* hint;
};
extern const Mount mounts[];
extern const int mount_count;
struct MountSpring { double normal=0, sideways=0; }; // N/mm per mm^2: stress for every mm it moves
MountSpring mount_spring(const Patch& anchor, const TriMesh& mesh, const Features& features, float mm, double area);

struct Frame { // turns results the way the model stands on the screen
	bool turned = false;
	Mat3 turn;
	Vec3 shift; // mm
	Vec3 operator()(Vec3 p) const { return turned ? turn*p+shift : p; }
	Vec3 direction(Vec3 d) const { return turned ? turn*d : d; }
};

struct Force {
	Patch place;
	float newton = 49.03f;
	float turn=0, tilt=-90; // direction: turn 0 = +x, 90 = +y; tilt 90 = up
	Vec3 direction() const;
	void aim(Vec3 d);
};
struct Part { // everything that changes the result
	float mm = 100;       // longest side
	Material material = materials[0];
	Vec3 layers = {0, 0, 1}; // the direction the printer stacked the layers in, any length but 0; in the coordinates of the model file
	float infill = 1;     // 0..1
	int pattern = PATTERN_GRID; // Pattern of the infill
	float wall = 1.2f;    // mm, solid shell around the infill
	float line = 0.4f;    // mm, width of a printed line: "wall" is shown as a number of them
	float layer = 0.2f;   // mm, only for the picture
	std::shared_ptr<const GCode> printed; // the real lines, instead of infill and wall; the mesh has to be made from it
	std::vector<Patch> anchors;
	std::vector<Force> forces;
	bool pockets = true;  // with "printed": calculate the lines with the empty pockets between them; false: averaged in every block
	int detail = 1;       // see details[]
	int tear_detail = 0;  // the same for the stretch test, which takes many rounds; only the tests change it
	bool gpu = true;
	bool folding = true;  // also find out when it folds sideways (buckles)
	Frame frame;          // only passed on to the result
};
struct Detail { const char* name; int unknowns; const char* hint; };
const int detail_count = 4;
extern const Detail details[detail_count];

struct WeakSpot {
	Vec3 p;            // mm from the middle of the model, on the screen
	float usage = 0;   // 1 = breaks
	bool layers = false; // the layers come apart, instead of the plastic itself
};
enum Place : uint8_t { PLACE_WALL, PLACE_SKIN, PLACE_INFILL, PLACE_JOINT, PLACE_COUNT }; // outer and inner walls; top, bottom and other full areas; infill; where infill meets the rest
extern const char* const place_names[PLACE_COUNT];
struct PlaceLoad { // the highest load in one part of a print
	float usage = 0; // 1 = breaks; 0: there is none of it
	Vec3 p;
	bool layers = false;
};
enum Peak : uint8_t { PEAK_REAL, PEAK_CORNER, PEAK_ANCHOR, PEAK_FORCE, PEAK_HOLE }; // what makes the load so high at the weakest spot: nothing special; a sharp inner corner; the edge of an anchor or of a force; a hole on a springy mount
struct Result {
	bool ok=false, cancelled=false;
	std::string error, warning;
	int n[3] = {0, 0, 0}; // cells
	Vec3 cell;            // mm
	std::vector<uint8_t> solid; // per cell, only what is connected to an anchor
	// per node, (n[0]+1)*(n[1]+1)*(n[2]+1), x fastest
	std::vector<uint8_t> used;
	std::vector<Vec3> move;   // mm
	std::vector<float> usage; // 1 = breaks
	std::vector<WeakSpot> weak; // weakest first
	Peak peak = PEAK_REAL;      // kind of weak[0]: if it isn't real, a small rounding, or a softer mount, would lower the load there a lot
	WeakSpot away;              // then: the weakest place away from such spots; usage 0: there is none
	float spot = 0;             // mm, the load is an average over a spot of about this size
	bool coarse = false;        // the blocks are too coarse for that, so weak[0] at a sharp corner is an estimate
	float bend = 0;       // largest movement, mm
	float give = 0;       // largest movement at the springy anchors, mm. Part of "bend"
	float grams = 0;
	bool pockets = false;       // calculated with the real pockets of a G-code
	float cells_per_line=0, cells_per_pocket=0; // how fine that was: blocks across a printed line and across a pocket
	float lost = 0;             // share of the plastic that hangs too loosely to count
	PlaceLoad places[PLACE_COUNT]; // only with pockets
	std::vector<uint8_t> kind;  // per cell, Place, only with pockets
	float cells_across = 0; // thickness at the weakest spot, in cells
	size_t cells=0, unknowns=0;
	int iterations = 0;
	double seconds = 0;
	// ---- folding sideways (buckling): long thin parts that are pushed bow out long before the material breaks
	bool fold_checked = false;
	float folds_ideal = 0;  // at this many times the forces a perfectly straight, springy part folds. 0: far above the first damage, or never
	float folds = 0;        // a real one, which is a bit crooked and gives a little before it breaks; see real_folding()
	bool folds_first = false; // before anything breaks, so this is what limits the part
	std::vector<Vec3> fold; // per node, the shape it folds into: the largest movement is 1. Its sign means nothing: it can go either way
	Vec3 fold_at;           // where it bows out most, on the screen
	double fold_seconds = 0;
	int fold_steps = 0;
	float damage() const { return weak.empty()||!(weak[0].usage>0) ? 0 : 1/weak[0].usage; } // times the forces
	float limit() const { return folds_first ? folds : damage(); } // times the forces: whatever comes first
	std::shared_ptr<Result> folded(float mm) const; // for the view: moved into that shape by at most mm; "usage" is the share of the largest movement
	std::string device;
	Vec3 node(int i, int j, int k) const { return {(i-0.5f*n[0])*cell.x, (j-0.5f*n[1])*cell.y, (k-0.5f*n[2])*cell.z}; }
	size_t index(int i, int j, int k) const { return i+(size_t)(n[0]+1)*(j+(size_t)(n[1]+1)*k); }
	Frame frame; // everything here is in the coordinates of the model file, except weak[] and at()
	Vec3 shown(int i, int j, int k) const { return frame(node(i, j, k)); }
	bool inside(Vec3 p) const; // of a solid cell
	bool at(Vec3 p, Vec3& move, float& usage) const; // interpolated; false if there is no material near this point
};

// The part is pulled farther and farther until it snaps.
struct StretchStep {
	float move = 0; // of the place where the force acts, along the force, mm. Without what springy anchors add
	float load = 0; // times the forces
	std::shared_ptr<Result> state; // "usage" is the stretch compared with the one at which it breaks; "solid" without what is broken
};
struct Stretch {
	std::string error;
	float folds = 0;                // like Result::folds: the test itself doesn't see it when the part folds sideways, so above this load it means nothing. 0: no risk
	bool done = false;
	float most = 0;                 // the most stretched place, compared with where it breaks
	std::vector<StretchStep> steps; // the first one is 0, 0
	float give_load=0, give_move=0; // the load falls 10 % behind that of a perfectly springy part; 0: it never does
	float peak_load=0, peak_move=0;
	float crack_move = 0;           // the first bit breaks; 0: nothing does
	bool snapped = false;
	bool layers = false;            // the first crack is between layers
	std::vector<std::pair<Place, float>> tears; // with pockets: which part of the print tears first, second..., and at which load. After the highest load it is only a consequence
};

// Load at which a real part folds, all in the same unit. "ideal": from the calculation for a perfect part, "damage": first damage without folding.
float real_folding(float ideal, float damage);

enum Stage { DIVIDING, PREPARING, SOLVING, FINDING, FOLDING };
static const char* const stage_names[] = { "Dividing into small blocks", "Preparing the equations", "Solving", "Finding the weak spots", "Checking if it folds sideways" };
typedef std::function<bool(Stage stage, float share)> Watch; // share: 0..1 of this stage, never falling. Return false to cancel

class Analysis { // keeps what can be used again when only the forces change
public:
	Result run(const TriMesh& mesh, const Features& features, const Part& part, const Watch& watch = {}); // cancelled: Result::cancelled
	// "progress" is called after every step and returns false to stop
	Stretch stretch(const TriMesh& mesh, const Features& features, Part part, const std::function<bool(const Stretch&)>& progress, const Watch& watch = {}); // "watch" is only for its first part, and to cancel in between
private:
	Result calculate(const TriMesh& mesh, const Features& features, const Part& part, const Watch& watch);
	double fill_from_lines(const Part& part, const TriMesh& mesh);
	void prepare_infill(const Part& part, Pattern pattern, float density); // sets infill_ and sparse_
	void equations(Matrix& m, const Part& part, const std::vector<float>& soft) const; // soft: per cell, 1 = springy as usual; empty: all of them
	void give_to_solver(const Part& part);
	const float* softened(); // stiffness of every cell for the solver, with soft_
	std::vector<float> soft_;   // of every cell in the stretch test, 1 = springy as usual; empty: all of them
	std::vector<float> factor_, softened_;
	void find_folding(Result& r, const Part& part, const std::function<void(float)>& at); // after the normal result
	std::vector<size_t> where_; // node of every movable number
	std::vector<double> rhs_, x_; // of the last run
	std::vector<uint8_t> skip_;   // nodes right at anchors and forces
	float highest_ = 0;           // load of single nodes, without the average over a spot: where the stretch test starts
	LinearSolver solver_;
	std::string key_;
	Result base_; // grid
	std::vector<float> fill_; // stiffness of every cell, 1 = solid plastic. With averaged infill: only its share of solid plastic
	std::vector<float> sparse_; // share of every cell that is averaged infill; empty: there is none
	struct Infill;            // averaged infill as a material
	std::shared_ptr<Infill> infill_;
	std::vector<float> part_; // how much of every cell is inside of the model
	bool fill_pockets(const GCode& g, const TriMesh& mesh, float mm, std::vector<uint8_t>& mask); // the plastic in every cell
	struct Pockets;             // cells with plastic of any shape
	std::shared_ptr<Pockets> pockets_;
	struct Cut;                 // a cell that the surface goes through
	std::vector<std::shared_ptr<const Cut>> cuts_;
	std::vector<int32_t> cut_;  // which of them every cell is, -1: whole
	enum : uint8_t { HELD_SOFTLY=1, HELD_IN_HOLE, HELD_FIRMLY };
	std::vector<uint8_t> held_; // per node: is it at an anchor, and does that make a peak of the load at its edge?
	std::vector<Blocks::Spring> springs_; // of springy anchors
	std::vector<int32_t> number_; // of every node that can move; -1 anchored, -2 no material
};
