#pragma once
#include "analysis.hpp"
#include <vector>

struct Viewport { float x=0, y=0, w=1, h=1; }; // on screen, y down

class Camera { // turns around "focus"; everything in mm from the middle of the model
public:
	float rx=-0.9f, ry=0.42f, zoom=1; // rx: 0 = looking from +x, ry: 0 = level
	Vec3 focus;
	float size = 100; // of the model
	Viewport view;
	void reset() { rx=-0.9f; ry=0.42f; zoom=1; focus={}; turning_=false; }
	void axes(Vec3& right, Vec3& up, Vec3& toward) const;
	Vec3 eye() const;
	bool project(Vec3 p, float& x, float& y) const;
	void ray(float x, float y, Vec3& origin, Vec3& direction) const;
	void orbit(float dx, float dy);
	void pan(float dx, float dy);
	void look_from(Vec3 direction);
	void animate(float seconds);
	void matrix(float m[16]) const; // for OpenGL
	float mm_per_pixel() const;
private:
	bool turning_ = false;
	float to_rx_=0, to_ry_=0;
};

struct Look {
	bool result = false;     // colors; else plain material
	bool by_bending = false; // color
	float top = 1;           // value at the red end of the scale
	float scale = 1;         // of the forces, compared with those the result was made for
	float exaggerate = 0;    // of the bending
	int slice_axis = -1;     // cut open
	float slice = 0;         // mm
	bool cells = false;
	bool lines = false;      // of the G-code, up to this height
	float lines_top = 1e30f; // mm, in the coordinates of the file
	bool layers = false;     // show the layers of the print
	Vec3 layer_direction = {0, 0, 1};
	float layer = 0.2f, layer_start = 0; // mm; height, bottom of the print
	bool cracks = false;     // black where the value is above 1
};
struct Colored { std::vector<PatchTriangle> triangles; float r, g, b; Vec3 center; float radius; }; // radius 0: not round

class Renderer {
public:
	void init();
	void set_model(const TriMesh& mesh, float mm);
	void set_result(const Result* result); // nullptr: none
	void draw(const Camera& camera, const Look& look, const std::vector<Colored>& marks, int fb_width, int fb_height, float fb_scale);
	void set_lines(const GCode* g, Vec3 center, float scale, const Frame& frame); // nullptr: none
	void close();
private:
	struct Buffer { unsigned vao=0, vbo=0; int count=0; };
	void fill(Buffer& b, const std::vector<float>& data);
	unsigned program_ = 0;
	Buffer model_, cells_, slice_, marks_, lines_;
	const GCode* gcode_ = nullptr;
	Vec3 gcode_center_;
	std::vector<uint8_t> outside_; // lines that can be seen from outside
	Frame gcode_frame_;
	float gcode_scale_=1, lines_top_=0;
	bool lines_ready_=false, lines_inside_=false;
	void rebuild_lines(float top, bool inside); // inside: also what the walls hide, for looking into a cut
	std::vector<float> base_; // display mesh: 18 floats per triangle, in mm
	std::vector<float> scratch_;
	const Result* result_ = nullptr;
	int slice_axis_ = -1;
	float slice_at_ = 0;
	bool cells_ready_ = false;
	void rebuild_model();
	void rebuild_cells();
	void rebuild_slice(int axis, float at);
};
