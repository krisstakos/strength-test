#include "model.hpp"
#include "verdict.hpp"
#include "setup.hpp"
#include "tests.hpp"
#include "view.hpp"
#include "imgui.h"
#include "imgui_internal.h"
#include "backends/imgui_impl_glfw.h"
#include "backends/imgui_impl_opengl3.h"
#include "lodepng.h"
#include <strings.h>
#include <GLFW/glfw3.h>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <functional>
#include <mutex>
#include <stdexcept>
#include <thread>

using std::string;
typedef std::chrono::steady_clock Clock;
static double seconds_since(Clock::time_point t) { return std::chrono::duration<double>(Clock::now()-t).count(); }
static const float gravity = 9.80665f;

static string number(double x, int digits) { // 1234.5 with 2 digits -> 1200
	if(!(fabs(x)>0)||!std::isfinite(x)) return "0";
	const int d = digits-1-(int)std::floor(std::log10(fabs(x))+1e-9);
	const double k = std::pow(10.0, d);
	char b[48];
	snprintf(b, sizeof(b), "%.*f", std::clamp(d, 0, 6), std::round(x*k)/k);
	return b;
}
static string weight_text(double newton, int digits=2) {
	const double kg = newton/gravity;
	return kg<0.995 ? number(1000*kg, digits)+" g" : kg<9950 ? number(kg, digits)+" kg" : number(kg/1000, digits)+" t";
}
static bool same(const Vec3& a, const Vec3& b) { return a.x==b.x&&a.y==b.y&&a.z==b.z; }
static bool same(const Patch& a, const Patch& b) { return a.kind==b.kind&&same(a.point, b.point)&&same(a.normal, b.normal)&&a.radius==b.radius&&a.mount==b.mount&&(a.firm==b.firm||mounts[a.mount].kind!=Mount::OWN); }
static bool same(const Material& a, const Material& b) {
	return a.stiffness==b.stiffness&&a.stiffness_z==b.stiffness_z&&a.strength==b.strength&&a.strength_z==b.strength_z&&a.stretch==b.stretch&&a.stretch_z==b.stretch_z&&a.density==b.density&&a.printed==b.printed;
}
// True if b is the same as a, only with all forces k times as large: then the result just has to be scaled.
static bool scaled(const Part& a, const Part& b, float& k) {
	if(a.mm!=b.mm||!same(a.material, b.material)||!same(a.layers, b.layers)||a.infill!=b.infill||a.wall!=b.wall||a.detail!=b.detail||a.gpu!=b.gpu||a.folding!=b.folding||a.printed!=b.printed||(a.printed&&a.pockets!=b.pockets)||(!a.printed&&a.infill<0.995f&&a.pattern!=b.pattern)) return false;
	if(a.anchors.size()!=b.anchors.size()||a.forces.size()!=b.forces.size()||a.forces.empty()) return false;
	for(size_t i=0; i<a.anchors.size(); i++) if(!same(a.anchors[i], b.anchors[i])) return false;
	k = -1;
	for(size_t i=0; i<a.forces.size(); i++) {
		const Force &f=a.forces[i], &g=b.forces[i];
		if(!same(f.place, g.place)||f.turn!=g.turn||f.tilt!=g.tilt) return false;
		if(f.newton<=0||g.newton<=0) { if(f.newton!=g.newton) return false; continue; }
		const float q = g.newton/f.newton;
		if(k<0) k = q;
		else if(fabsf(q/k-1)>1e-5f) return false;
	}
	return k>0;
}


class Worker { // calculates in the background, always the newest job
public:
	struct Status { // what it is doing now
		bool active=false, pull=false, again=false; // again: once more on the processor, because the graphics card failed
		Stage stage = DIVIDING;
		float share=0, all=0;        // of this stage and of everything, 0..1
		double seconds=0, stage_seconds=0;
		double left() const { // seconds, or -1. Only solving is steady enough to tell
			return stage==SOLVING&&share>0.25f&&stage_seconds>0.7 ? stage_seconds*(1-share)/share : -1;
		}
	};
	Worker() : thread_([this] { loop(); }) {}
	~Worker() {
		{ std::lock_guard<std::mutex> lock(mutex_); stop_ = true; }
		wake_.notify_all();
		thread_.join();
	}
	struct Done { std::shared_ptr<Model> model; Part part; Result result; bool pull=false; Stretch stretch; }; // pull: the break test
	void start(std::shared_ptr<Model> model, const Part& part, bool pull=false) { // stops what is running
		{ std::lock_guard<std::mutex> lock(mutex_); next_ = std::make_unique<Done>(); next_->model = model; next_->part = part; next_->pull = pull; cancel_ = false; status_ = Status(); started_ = stage_started_ = Clock::now(); }
		wake_.notify_all();
	}
	std::unique_ptr<Done> take() { std::lock_guard<std::mutex> lock(mutex_); return std::move(done_); }
	// something cancelled counts as over right away, though it can take a second until the thread notices
	bool busy() { std::lock_guard<std::mutex> lock(mutex_); return next_ ? !next_->pull : working_&&!cancel_&&!pulling_; }
	bool pulling() { std::lock_guard<std::mutex> lock(mutex_); return next_ ? next_->pull : working_&&!cancel_&&pulling_; }
	void cancel() { std::lock_guard<std::mutex> lock(mutex_); next_.reset(); done_.reset(); cancel_ = true; }
	bool idle() { std::lock_guard<std::mutex> lock(mutex_); return !next_&&!working_; } // really
	Status status() {
		std::lock_guard<std::mutex> lock(mutex_);
		Status s = status_;
		s.active = next_||(working_&&!cancel_)||done_; // done_: finished, but not on the screen yet
		s.pull = next_ ? next_->pull : pulling_;
		s.seconds = std::chrono::duration<double>(Clock::now()-started_).count();
		s.stage_seconds = std::chrono::duration<double>(Clock::now()-stage_started_).count();
		return s;
	}
private:
	bool watch(Stage stage, float share) { // called by the calculation
		std::lock_guard<std::mutex> lock(mutex_);
		if(stop_||next_||cancel_) return false;
		if(status_.all==0&&stage==SOLVING) only_solving_ = true; // grid and equations are still there from last time
		if(stage!=status_.stage) stage_started_ = Clock::now();
		status_.stage = stage;
		status_.share = share;
		static const float parts[2][2][6] = { // where each stage starts, of the time, measured
			{{0, 0.25f, 0.62f, 0.98f, 0.99f, 0.99f}, {0, 0.17f, 0.41f, 0.65f, 0.66f, 0.99f}},   // without and with the check for folding
			{{0, 0, 0, 0.98f, 0.99f, 0.99f}, {0, 0, 0, 0.38f, 0.40f, 0.99f}} };                 // the same when only solving is left
		static_assert(FOLDING==4, "one more than the last stage has to fit in the table");
		const float* const part = parts[only_solving_][folding_];
		const float all = part[stage]+share*(part[stage+1]-part[stage]);
		status_.all = std::max({status_.all, all, 1e-4f});
		return true;
	}
	void loop() {
		Analysis analysis;
		std::shared_ptr<Model> last; // keeps the mesh alive that "analysis" remembers by its address
		while(true) {
			std::unique_ptr<Done> job;
			{
				std::unique_lock<std::mutex> lock(mutex_);
				wake_.wait(lock, [this] { return stop_||next_; });
				if(stop_) return;
				job = std::move(next_);
				working_ = true;
				only_solving_ = false;
				pulling_ = job->pull;
				folding_ = job->part.folding;
			}
			for(int attempt=0; attempt<2; attempt++) try {
				const Model& m = job->model->straight();
				Part p = in_file(job->part, *job->model);
				if(attempt) {
					p.gpu = false;
					std::lock_guard<std::mutex> lock(mutex_);
					status_ = Status();
					status_.again = true;
					only_solving_ = false;
				}
				const Watch watching = [this](Stage stage, float share) { return watch(stage, share); };
				if(job->pull) {
					size_t sent = 0;
					job->stretch = analysis.stretch(m.mesh, m.features, p, [&](const Stretch& s) {
						std::lock_guard<std::mutex> lock(mutex_);
						if(stop_||next_||cancel_) return false;
						if(s.steps.size()>sent) { // show it while it grows
							sent = s.steps.size();
							done_ = std::make_unique<Done>();
							done_->model=job->model; done_->part=job->part; done_->pull=true; done_->stretch=s;
						}
						return true;
					}, watching);
				} else job->result = analysis.run(m.mesh, m.features, p, watching);
				break;
			} catch(const std::bad_alloc&) { job->result = Result(); job->result.error = job->stretch.error = "Not enough memory. Choose a coarser detail level."; break; }
			catch(const std::exception& e) { job->result = Result(); job->result.error = job->stretch.error = e.what(); if(!job->part.gpu) break; }
			last = job->model;
			std::lock_guard<std::mutex> lock(mutex_);
			working_ = false;
			const bool nothing = job->pull ? !job->stretch.done&&job->stretch.steps.size()<2 : job->result.cancelled;
			if(!nothing&&!next_&&!(cancel_&&!job->pull)) done_ = std::move(job);
		}
	}
	std::mutex mutex_;
	std::condition_variable wake_;
	std::unique_ptr<Done> next_, done_;
	bool stop_=false, working_=false, pulling_=false, cancel_=false, only_solving_=false, folding_=false;
	Status status_;
	Clock::time_point started_, stage_started_;
	std::thread thread_; // last, so that everything else exists when it starts
};

static string material_word(const string& name) { return name.substr(0, name.find(" (")); } // "PC (polycarbonate)" -> "PC"

static string direction_name(Vec3 d) { // of the layers: up and down are the same
	const float a[3] = {fabsf(d.x), fabsf(d.y), fabsf(d.z)};
	for(int i=0; i<3; i++) if(a[i]>0.9998f*length(d)) return string(1, "XYZ"[i]);
	return number(acosf(std::min(a[2]/length(d), 1.0f))*180/3.14159265f, 2)+" deg from Z";
}

struct App {
	Worker worker;
	std::shared_ptr<Model> model;
	Part part;
	Camera camera;
	Renderer renderer;
	std::shared_ptr<Worker::Done> shown; // the newest result, also while the next one is calculated
	Part asked;         // what the worker got last
	bool ever_asked = false;
	bool automatic = true; // calculate on every change
	bool cancelled = false; // by the user: wait for the button
	string settings_path;
	Clock::time_point changed_time = Clock::now();
	Part changed;       // to notice changes
	// ---- break test
	struct Curve { string name; int color = 0; Part part; std::vector<std::pair<float, float>> at; float give_move=0, crack_move=0; bool snapped=false; }; // mm, N
	std::vector<Curve> curves;           // earlier ones, for comparing
	std::shared_ptr<Worker::Done> pulled;
	int pull_color = 0;
	Part pull_part;                      // what is tested
	std::shared_ptr<Model> pull_model;
	bool pull_done=true, follow=true, playing=false, redraw=false;
	float pull_at = 0;                   // which step is on screen
	bool pull_fresh() const { float k; return pulled&&pulled->model==model&&pulled->stretch.steps.size()>1&&scaled(pulled->part, part, k); }
	bool pull_old() const { return pulled&&pulled->model==model&&pulled->stretch.steps.size()>1&&!pull_fresh(); } // of other settings
	const StretchStep* step() const { // only while the test is on screen
		if(tab!=TEST||!pull_fresh()||undeformed()) return nullptr;
		const auto& s = pulled->stretch.steps;
		const StretchStep& a = s[std::clamp((int)std::lround(pull_at), 1, (int)s.size()-1)];
		return a.state ? &a : nullptr;
	}
	static double total(const Part& p) { double n = 0; for(const Force& f : p.forces) n += f.newton; return n; }
	static Curve curve_of(const Worker::Done& d, int color) {
		Curve c;
		c.part = d.part;
		c.color = color;
		c.name = d.part.material.name;
		if(d.part.material.printed) c.name += ", layers "+direction_name(d.model->turn()*d.part.layers)+(d.part.infill<0.995f ? ", "+number(100*d.part.infill, 2)+" %" : "");
		for(const StretchStep& s : d.stretch.steps) c.at.push_back({s.move, (float)(s.load*total(d.part))});
		c.give_move=d.stretch.give_move; c.crack_move=d.stretch.crack_move; c.snapped=d.stretch.snapped;
		return c;
	}
	// ---- the same test with solid plastic: what more infill can bring at best
	std::shared_ptr<Worker::Done> full; // belongs to "pulled"
	std::shared_ptr<Worker::Done> weak; // the same with layers that stick badly
	bool comparing=false, comparing_weak=false;
	bool can_compare() const { return pull_fresh()&&pull_done&&pulled->stretch.done&&pulled->stretch.error.empty()&&part.material.printed&&(part.printed ? part.printed->infill : part.infill)<0.995f; }
	const Stretch* full_test() const { return full&&full->stretch.done&&full->stretch.error.empty() ? &full->stretch : nullptr; }
	bool can_weaken() const { return pull_fresh()&&pull_done&&pulled->stretch.done&&pulled->stretch.error.empty()&&part.material.printed; }
	const Stretch* weak_test() const { return weak&&weak->stretch.done&&weak->stretch.error.empty() ? &weak->stretch : nullptr; }
	void start_weaken() {
		Part p = pulled->part;
		p.material.strength_z = weak_layers(p.material);
		weak.reset();
		comparing = comparing_weak = true;
		if(worker.busy()) ever_asked = false;
		worker.start(model, p, true);
	}
	void start_compare() {
		comparing_weak = false;
		Part p = pulled->part;
		p.printed = nullptr;
		p.infill = 1;
		full.reset();
		comparing = true;
		if(worker.busy()) ever_asked = false; // it starts again after the test
		worker.start(model, p, true);
	}
	void add_curve(const Worker::Done& d, const char* what) {
		if(curves.size()>2) curves.erase(curves.begin());
		int color = 0;
		for(; color<3; color++) { bool used = color==pull_color; for(const Curve& c : curves) used |= c.color==color; if(!used) break; }
		curves.push_back(curve_of(d, color));
		curves.back().name += what;
	}
	void start_pull() {
		if(part.anchors.empty()||part.forces.empty()) return;
		full.reset();
		weak.reset();
		comparing = false;
		if(pulled&&pulled->model==model&&pulled->stretch.steps.size()>2) { // keep the last curve
			const Curve c = curve_of(*pulled, pull_color);
			curves.erase(std::remove_if(curves.begin(), curves.end(), [&](const Curve& o) { float k; return o.name==c.name&&scaled(o.part, c.part, k); }), curves.end());
			float k;
			if(!scaled(c.part, part, k)) curves.push_back(c);
			if(curves.size()>3) curves.erase(curves.begin());
		} else if(pulled&&pulled->model!=model) curves.clear();
		for(pull_color=0; pull_color<3; pull_color++) { bool used = false; for(const Curve& c : curves) used |= c.color==pull_color; if(!used) break; }
		pulled.reset();
		if(worker.busy()) ever_asked = false; // this stops it; it starts again after the test
		pull_part = part;
		pull_model = model;
		pull_done = false;
		follow = true;
		playing = false;
		pull_at = 1;
		worker.start(model, part, true);
	}
	bool fresh() const { float k; return step()||(shown&&shown->model==model&&scaled(shown->part, part, k)); } // the result belongs to what is on screen
	float scale() const { float k; return step() ? 1 : shown&&scaled(shown->part, part, k) ? k : 1; }
	// ---- the shape in which it folds sideways
	bool by_folding = false;
	mutable std::shared_ptr<const Result> folded;     // made for "folded_of"
	mutable std::shared_ptr<Worker::Done> folded_of;
	bool can_show_folding() const { return !step()&&shown&&shown->model==model&&shown->result.ok&&!shown->result.fold.empty(); }
	const Result* fold_shape() const {
		if(!by_folding||!can_show_folding()) return nullptr;
		if(folded_of!=shown) { folded = shown->result.folded(0.07f*part.mm); folded_of = shown; }
		return folded.get();
	}
	const Result* result() const { if(const StretchStep* s = step()) return s->state.get(); if(const Result* f = fold_shape()) return f; return shown&&shown->model==model&&shown->result.ok ? &shown->result : nullptr; }

	string message;
	bool message_is_error = false;
	Clock::time_point message_time;
	int up_axis = 0; // 0 = as in the file, 1 = y up
	string model_path;
	Shape example = SHAPE_BRACKET; // if there is no model_path
	string setup_dir, setup_name, autosaved;
	Clock::time_point autosave_time = Clock::now();
	bool want_save=false, want_shot=false;
	char name_input[96] = "";
	// view
	bool lines = false;   // of the G-code
	float lines_top = 1;  // 0..1 of the height
	bool show_axes=true, show_layers=true, by_bending=false, to_breaking=false, cells=false, cut=false;
	int cut_axis = 1;
	float cut_at = 0; // -0.5..0.5
	float exaggerate = 1;
	float shown_bend = 0; // follows the wanted value smoothly
	// file dialog result, filled by a background thread
	std::mutex dialog_mutex;
	string dialog_result;
	std::atomic<bool> dialog_open{false};
	// mouse
	enum Drag { NONE, ORBIT, PAN, CUBE, SLIDE_ANCHOR, SLIDE_FORCE, TURN_FORCE } drag = NONE;
	enum Tab { NO_TAB, ANCHORS, FORCES, MATERIAL, TEST, MODEL, VIEW } tab=ANCHORS, show_tab=NO_TAB;
	enum Placing { NOTHING, ANCHOR, FORCE, BED, FLOOR } placing = NOTHING; // the next click on the model puts one there
	int anchor=0, force=0; // selected
	Vec3 cube_target;
	bool cube_dragged = false;
	std::vector<std::vector<PatchTriangle>> covers; // of anchors, then forces
	std::vector<Patch> covers_of;
	float covers_mm = 0;
	std::vector<bool> spot_hidden;

	void say(const string& text, bool error=false) {
		message = text;
		message_is_error = error;
		message_time = Clock::now();
		if(error) fprintf(stderr, "%s\n", text.c_str());
	}
	Vec3 half() const { return part.mm*model->mesh.half; } // mm
	bool undeformed() const { return placing!=NOTHING||drag>=SLIDE_ANCHOR; }
	Vec3 moved(Vec3 p) const { // where this point is on the screen while the part is drawn bent
		Vec3 m;
		float u;
		const Result* r = result();
		return r&&shown_bend!=0&&r->at(p, m, u) ? p+(shown_bend*scale())*m : p;
	}
	bool pick(float x, float y, Vec3& point, Vec3& normal, uint32_t& triangle) const {
		Vec3 o, d;
		camera.ray(x, y, o, d);
		float t;
		if(!hit(model->mesh, (1/part.mm)*o, d, t, triangle)) return false;
		point = o+(t*part.mm)*d;
		const Vec3* v = &model->mesh.v[3*triangle];
		normal = cross(v[1]-v[0], v[2]-v[0]);
		normal = (1/std::max(length(normal), 1e-20f))*normal;
		if(dot(normal, d)>0) normal = -1.0f*normal; // toward the viewer
		return true;
	}
	Patch place_at(Vec3 point, Vec3 normal, uint32_t triangle, bool for_anchor) const { // hole, whole flat side or a spot
		Patch p;
		p.point = point;
		p.normal = normal;
		p.radius = 0.04f*part.mm;
		for(const auto& h : model->features.holes) if(std::find(h.wall.begin(), h.wall.end(), triangle)!=h.wall.end()) return in_hole(h);
		const int f = model->features.face_of[triangle];
		if(for_anchor&&f>=0&&model->features.faces[f].area*part.mm*part.mm>4*3.14f*p.radius*p.radius) p.kind = Patch::FACE;
		return p;
	}
	Patch in_hole(const Features::Hole& h) const { Patch p; p.kind = Patch::HOLE; p.point = part.mm*h.center; p.normal = h.axis; p.radius = 0.04f*part.mm; return p; }
	void add_anchor(const Patch& p) { part.anchors.push_back(p); anchor = (int)part.anchors.size()-1; show_tab = ANCHORS; }
	void add_force(const Patch& p) {
		Force f;
		if(!part.forces.empty()) { f = part.forces[std::clamp(force, 0, (int)part.forces.size()-1)]; }
		f.place = p;
		part.forces.push_back(f);
		force = (int)part.forces.size()-1;
		show_tab = FORCES;
	}
	bool taken(const Patch& p) const {
		for(const Patch& a : part.anchors) if(a.kind==p.kind&&length(a.point-p.point)<0.01f) return true;
		for(const Force& f : part.forces) if(f.place.kind==p.kind&&length(f.place.point-p.point)<0.01f) return true;
		return false;
	}
	Vec3 wanted_angles;           // of the sliders
	float layer_tilt=0, layer_turn=0;
	Vec3 layers_shown() const { return model->turn()*part.layers; }
	void set_layers(Vec3 shown) { part.layers = model->turn().back()*((1/length(shown))*shown); }
	void turn_model(Vec3 angles) { // anchors and forces move along; forces keep their direction in the room
		const auto next = turned(model, angles);
		const float mm = part.mm/model->mesh.source_size*next->mesh.source_size;
		const Frame a=model->frame(part.mm), b=next->frame(mm);
		auto move = [&](Patch& p) {
			if(a.turned) { p.point = a.turn.back()*(p.point-a.shift); p.normal = a.turn.back()*p.normal; }
			p.point = b(p.point);
			p.normal = b.direction(p.normal);
		};
		for(Patch& p : part.anchors) move(p);
		for(Force& f : part.forces) move(f.place);
		model = next;
		part.mm = mm;
		wanted_angles = angles;
		renderer.set_model(model->mesh, mm);
		give_lines();
		camera.size = mm;
		camera.focus = {};
		cut_at = 0;
		forget_results();
	}
	void turn_by(const Mat3& m) { turn_model(angles_of(m*model->turn())); }
	void forget_results() {
		shown.reset();
		pulled.reset();
		full.reset();
		weak.reset();
		comparing = false;
		curves.clear();
		worker.cancel();
		pull_done = redraw = true;
		ever_asked = cancelled = false;
	}
	void set_mesh(TriMesh mesh, float mm, std::shared_ptr<const GCode> gcode=nullptr) {
		auto m = std::make_shared<Model>();
		m->gcode = gcode;
		m->mesh = std::move(mesh);
		m->features = find_features(m->mesh, mm);
		use(m, mm);
	}
	std::shared_ptr<Model> sized(const Model& old, Vec3 angles, float mm) const { // screw holes depend on the real size
		auto file = std::make_shared<Model>(old.straight());
		file->features = find_features(file->mesh, mm/old.mesh.source_size*file->mesh.source_size);
		return turned(file, angles);
	}
	void use(std::shared_ptr<Model> m, float mm) { // with nothing attached to it yet
		model = m;
		part.mm = mm;
		part.printed = m->gcode;
		wanted_angles = m->angles;
		lines_top = 1;
		if(!m->gcode) lines = false;
		part.anchors.clear();
		part.forces.clear();
		placing = NOTHING;
		anchor = force = 0;
		forget_results();
		shown_bend = 0;
		cut = false;
		if(renderer_ready) { renderer.set_model(model->mesh, mm); give_lines(); }
		camera.size = mm;
		camera.reset();
	}
	bool renderer_ready = false;
	void give_lines() { renderer.set_lines(model->gcode.get(), model->straight().mesh.source_center, part.mm/model->mesh.source_size, model->frame(part.mm)); }
	void resize(float mm) { // everything grows along
		const float k = mm/part.mm;
		part.mm = mm;
		for(Patch& p : part.anchors) { p.point = k*p.point; p.radius *= k; }
		for(Force& f : part.forces) { f.place.point = k*f.place.point; f.place.radius *= k; }
		camera.focus = k*camera.focus;
		camera.size = mm;
		model = sized(*model, model->angles, mm);
		renderer.set_model(model->mesh, mm);
		give_lines();
		forget_results();
	}
	void load_shape(Shape shape) {
		model_path.clear();
		setup_name.clear();
		example = shape;
		TriMesh m = make_shape(shape);
		const float mm = m.source_size;
		set_mesh(std::move(m), mm);
		const Vec3 h = half();
		Patch a;
		Force f;
		a.kind = Patch::FACE;
		a.point = {-h.x, 0, 0};
		a.normal = {-1, 0, 0};
		f.place.normal = {0, 0, 1};
		f.newton = 2*gravity;
		if(shape==SHAPE_BRACKET) {
			for(const auto& hole : model->features.holes) part.anchors.push_back(in_hole(hole));
			f.place.point = {h.x-8, 0, -h.z+6};
		} else if(shape==SHAPE_HOOK) {
			a.point.z = h.z-20;
			part.anchors = {a};
			f.place.point = {0, 0, -h.z+5};
			f.newton = 5*gravity;
		} else if(shape==SHAPE_BEAM) {
			part.anchors = {a};
			f.place.point = {h.x-5, 0, h.z};
		} else {
			part.anchors = {a};
			f.place = a;
			f.place.point = {h.x, 0, 0};
			f.place.normal = {1, 0, 0};
			f.turn = f.tilt = 0;
			f.newton = 50*gravity;
		}
		part.forces = {f};
	}
	// ---- setups
	static constexpr const char* last_session = "Last session";
	string setup_path(const string& name) const { return setup_dir+"/"+name+".strength"; }
	Setup setup() const {
		Setup a;
		a.part = part;
		a.lines = part.printed!=nullptr;
		a.material = part.material.name;
		a.model = model_path;
		a.example = example;
		a.up_axis = up_axis;
		a.angles = model->angles;
		a.unit_mm = part.mm/model->mesh.source_size;
		a.model_center = model->mesh.source_center;
		a.rx=camera.rx; a.ry=camera.ry; a.zoom=camera.zoom; a.focus=camera.focus;
		return a;
	}
	void save(string name) {
		for(char& c : name) if(c=='/'||(unsigned char)c<32) c = '-';
		while(!name.empty()&&(name.back()==' '||name.back()=='.')) name.pop_back();
		while(!name.empty()&&(name[0]==' '||name[0]=='.')) name.erase(0, 1);
		if(name.empty()) { say("Type a name for the setup.", true); return; }
		try {
			save_setup(setup_path(name), setup());
			setup_name = name;
			say("Saved the setup \""+name+"\"");
		} catch(const std::exception& e) { say(string("Saving failed: ")+e.what(), true); }
	}
	bool autosave_started=false, autosave_failed=false;
	void autosave() { // so that closing the window never loses anything
		if(seconds_since(autosave_time)<2||setup_dir.empty()) return;
		autosave_time = Clock::now();
		Setup a = setup();
		a.rx = a.ry = a.zoom = 0; // looking around is no change
		a.focus = {};
		const string text = write_setup(a);
		if(autosaved.empty()) { autosaved = text; return; }
		if(text==autosaved) return;
		const string path = setup_path(last_session);
		if(!autosave_started) { // keep the one of the session before
			std::error_code ec;
			std::filesystem::rename(path, setup_path("Session before last"), ec);
			autosave_started = true;
		}
		try { save_setup(path, setup()); autosaved = text; }
		catch(const std::exception& e) { if(!autosave_failed) say(string("Automatic saving failed: ")+e.what(), true); autosave_failed = true; }
	}
	void open_setup(const string& path) {
		Setup a;
		try { a = load_setup(path); }
		catch(const std::exception& e) { say(std::filesystem::path(path).filename().string()+": "+e.what(), true); return; }
		if(a.model.empty()) load_shape((Shape)a.example);
		else {
			const int old_axis = up_axis;
			up_axis = a.up_axis;
			if(!open(a.model)) { up_axis = old_axis; say("The 3D model of this setup can't be opened: "+a.model, true); return; }
			model = turned(model, a.angles);
			const TriMesh& m = model->mesh;
			if(a.unit_mm>0) { // the model file may have been changed since
				const Vec3 shift = a.unit_mm*(a.model_center-m.source_center);
				a.part.mm = std::clamp(a.unit_mm*m.source_size, 0.1f, 1e5f);
				for(Patch& p : a.part.anchors) p.point = p.point+shift;
				for(Force& f : a.part.forces) f.place.point = f.place.point+shift;
			}
		}
		if(a.model.empty()) model = turned(model, a.angles);
		use(sized(*model, a.angles, a.part.mm), a.part.mm);
		const auto gcode = model->gcode;
		part = a.part;
		part.printed = a.lines ? gcode : nullptr;
		if(a.zoom>0) { camera.rx=a.rx; camera.ry=std::clamp(a.ry, -1.5707f, 1.5707f); camera.zoom=std::clamp(a.zoom, 0.2f, 50.0f); camera.focus=a.focus; }
		const string name = std::filesystem::path(path).stem().string();
		setup_name = name==last_session||name=="Session before last" ? "" : name;
		show_tab = part.anchors.empty() ? ANCHORS : FORCES;
		say(setup_name.empty() ? "Opened the last session" : "Opened the setup \""+setup_name+"\"");
	}
	bool open(const string& path) {
		if(std::filesystem::path(path).extension()==".strength") { open_setup(path); return true; }
		try {
			if(is_gcode(path)) {
				const auto g = std::make_shared<const GCode>(load_gcode(path));
				TriMesh m = gcode_mesh(*g);
				const size_t k = path.find_last_of('/');
				m.name = path.substr(k==string::npos ? 0 : k+1);
				const float mm = m.source_size;
				model_path = path;
				set_mesh(std::move(m), mm, g);
				setup_name.clear();
				part.layers = {0, 0, 1}; // it was printed that way
				if(g->layer>0) part.layer = g->layer;
				if(g->infill>=0) part.infill = std::clamp(g->infill, 0.05f, 1.0f);
				if(find_pattern(g->pattern)>=0) part.pattern = find_pattern(g->pattern);
				part.pockets = true;
				if(g->walls>0&&g->line>0) { part.line = std::clamp(g->line, 0.2f, 1.2f); part.wall = g->walls*part.line; }
				string known;
				for(int i=material_count-1; i>=0; i--) if(materials[i].printed&&!g->filament.empty()&&!strcasecmp(material_word(materials[i].name).c_str(), g->filament.c_str())&&group_of(i)==0) { part.material = materials[i]; known = materials[i].name; }
				show_tab = ANCHORS;
				placing = model->features.holes.empty() ? ANCHOR : NOTHING;
				if(!g->warning.empty()) say(g->warning, true);
				else say("Loaded "+std::to_string(g->layers)+" layers of "+number(g->layer, 2)+" mm"+(known.empty() ? g->filament.empty() ? "" : ". Choose the material: "+g->filament+" is not in the list" : ", "+known)+". Now click where it is held.");
				return true;
			}
			TriMesh m = load_mesh(path);
			if(up_axis==1) m.y_up_to_z_up();
			const float mm = std::clamp(1000*m.unit*m.source_size, 0.1f, 1e5f);
			const string info = m.name+", "+number(mm, 4)+" mm long"+(m.unit==1.0f ? "" : " if the file is in mm");
			model_path = path;
			set_mesh(std::move(m), mm);
			setup_name.clear();
			show_tab = ANCHORS;
			placing = model->features.holes.empty() ? ANCHOR : NOTHING;
			say("Loaded "+info+". Now click where it is held.");
			return true;
		} catch(const std::exception& e) {
			const size_t k = path.find_last_of('/');
			say(path.substr(k==string::npos ? 0 : k+1)+": "+e.what(), true);
		}
		return false;
	}
	void show_file_dialog() {
		if(dialog_open.exchange(true)) return;
		std::thread([this] {
			string result;
			int status = -1;
			if(FILE* p = popen("zenity --file-selection --title='Open 3D model' --file-filter='3D models and setups | *.stl *.STL *.obj *.OBJ *.glb *.GLB *.gltf *.gcode *.GCODE *.gco *.g *.gcode.3mf *.strength' --file-filter='All files | *' 2>/dev/null", "r")) {
				char b[4096];
				while(fgets(b, sizeof(b), p)) result += b;
				status = pclose(p);
			}
			while(!result.empty()&&result.back()=='\n') result.pop_back();
			std::lock_guard<std::mutex> lock(dialog_mutex);
			dialog_result = status==0x7F00 ? "?" : result; // 127: zenity is not installed
			dialog_open = false;
		}).detach();
	}
	// ---- calculation
	bool complete() const { return !part.anchors.empty()&&!part.forces.empty(); }
	bool current() const { float k; return shown&&shown->model==model&&scaled(shown->part, part, k); } // the last calculation belongs to these settings
	bool old_result() const { return !step()&&shown&&shown->model==model&&shown->result.ok&&!current(); }
	void calculate() {
		if(!complete()) return;
		asked = part;
		ever_asked = true;
		cancelled = false;
		if(worker.pulling()&&!pull_done) { say("The break test stopped because something changed."); pull_done = true; }
		worker.start(model, part);
	}
	void cancel() {
		if(worker.pulling()) pull_done = true;
		else cancelled = true;
		worker.cancel();
	}
	void set_automatic(bool on) {
		automatic = on;
		if(on&&!current()&&!worker.busy()) { ever_asked = cancelled = false; }
		if(settings_path.empty()) return;
		Settings s;
		s.automatic = on;
		try { save_settings(settings_path, s); }
		catch(const std::exception& e) { say(string("The setting can't be saved: ")+e.what(), true); }
	}
	void update(bool mouse_down) {
		float k;
		if(!scaled(changed, part, k)&&!(changed.forces.empty()&&part.forces.empty())) {
			changed_time = Clock::now();
			if(worker.busy()&&!scaled(asked, part, k)) { worker.cancel(); ever_asked = false; } // nobody needs that result anymore
		}
		changed = part;
		if(std::unique_ptr<Worker::Done> d = worker.take()) if(d->model==model) {
			if(d->pull&&comparing) {
				std::shared_ptr<Worker::Done>& other = comparing_weak ? weak : full;
				other = std::move(d);
				if(other->stretch.done) {
					comparing = false;
					if(other->stretch.error.empty()) add_curve(*other, comparing_weak ? ", bad layers" : ", 100 %"); else say(other->stretch.error, true);
				}
			} else if(d->pull) {
				pulled = std::move(d);
				pull_done = pulled->stretch.done;
				if(pull_done&&!pulled->stretch.error.empty()) say(pulled->stretch.error, true);
				if(follow) pull_at = std::max(1.0f, (float)pulled->stretch.steps.size()-1);
			} else shown = std::move(d);
			redraw = true;
			spot_hidden.clear();
		}
		if(!pull_done&&!worker.pulling()) pull_done = true;
		if(comparing&&!worker.pulling()) comparing = false;
		if(!automatic||!complete()||mouse_down||seconds_since(changed_time)<0.15||(ever_asked&&scaled(asked, part, k))) return;
		if(worker.pulling()&&pull_model==model&&scaled(pull_part, part, k)) return; // after the test
		calculate();
	}
	void update_covers() {
		std::vector<Patch> now = part.anchors;
		for(const Force& f : part.forces) now.push_back(f.place);
		const bool all = covers_mm!=part.mm||covers_model!=model;
		covers.resize(now.size());
		covers_of.resize(now.size());
		for(size_t i=0; i<now.size(); i++) if(all||covers[i].empty()||!same(covers_of[i], now[i])) {
			Patch p = now[i];
			if(p.kind==Patch::SPOT) p.radius *= 1.25f; // the picture cuts it round
			covers[i] = cover(model->mesh, model->features, part.mm, p, std::min(part.mm/50, now[i].kind==Patch::SPOT ? now[i].radius/6 : 1e9f));
			covers_of[i] = now[i];
		}
		covers_mm = part.mm;
		covers_model = model;
	}
	std::shared_ptr<Model> covers_model;
	// arrow of a force: it ends at the surface when it pushes, and starts there when it pulls
	void arrow(const Force& f, Vec3& from, Vec3& to, bool& free_end_is_from) const {
		const Vec3 p=moved(f.place.point), d=f.direction();
		const float l = 0.24f*part.mm/std::max(1.0f, std::sqrt(camera.zoom));
		free_end_is_from = dot(d, f.place.normal)<0.05f&&f.place.kind!=Patch::HOLE;
		from = free_end_is_from ? p-l*d : p;
		to = free_end_is_from ? p : p+l*d;
	}
};

// ---------------------------------------------------------------- user interface

static void style() {
	ImGuiStyle& st = ImGui::GetStyle();
	ImGui::StyleColorsDark();
	st.WindowRounding=0; st.FrameRounding=5; st.GrabRounding=5; st.PopupRounding=6;
	st.WindowBorderSize=0; st.FramePadding={8, 5}; st.ItemSpacing={8, 7}; st.WindowPadding={14, 12};
	ImVec4* c = st.Colors;
	c[ImGuiCol_WindowBg] = {0.085f, 0.105f, 0.135f, 1};
	c[ImGuiCol_PopupBg] = {0.10f, 0.12f, 0.155f, 1};
	c[ImGuiCol_FrameBg] = {0.15f, 0.185f, 0.235f, 1};
	c[ImGuiCol_FrameBgHovered] = {0.19f, 0.235f, 0.30f, 1};
	c[ImGuiCol_FrameBgActive] = {0.22f, 0.27f, 0.35f, 1};
	c[ImGuiCol_Button] = {0.18f, 0.24f, 0.32f, 1};
	c[ImGuiCol_ButtonHovered] = {0.23f, 0.33f, 0.45f, 1};
	c[ImGuiCol_ButtonActive] = {0.16f, 0.42f, 0.62f, 1};
	c[ImGuiCol_SliderGrab] = c[ImGuiCol_CheckMark] = {0.30f, 0.72f, 0.95f, 1};
	c[ImGuiCol_SliderGrabActive] = {0.5f, 0.85f, 1, 1};
	c[ImGuiCol_Header] = {0.13f, 0.165f, 0.215f, 1};
	c[ImGuiCol_HeaderHovered] = {0.18f, 0.24f, 0.32f, 1};
	c[ImGuiCol_HeaderActive] = {0.2f, 0.28f, 0.38f, 1};
	c[ImGuiCol_TextDisabled] = {0.60f, 0.66f, 0.74f, 1};
}
static void hint(const char* text) {
	if(ImGui::IsItemHovered(ImGuiHoveredFlags_DelayNormal|ImGuiHoveredFlags_NoSharedDelay)) ImGui::SetTooltip("%s", text);
}
static bool slider(const char* label, float* v, float lo, float hi, const char* format, const char* tip=nullptr, ImGuiSliderFlags flags=0) {
	ImGui::TextUnformatted(label);
	if(tip) hint(tip);
	ImGui::SetNextItemWidth(-1);
	ImGui::PushID(label);
	const bool changed = ImGui::SliderFloat("##v", v, lo, hi, format, flags|ImGuiSliderFlags_AlwaysClamp);
	hint(tip ? tip : "Ctrl+click to type a number");
	ImGui::PopID();
	return changed;
}
static const ImU32 axis_colors[3] = { IM_COL32(255, 105, 95, 255), IM_COL32(115, 220, 105, 255), IM_COL32(105, 165, 255, 255) };
static const char* const axis_names[3] = { "X", "Y", "Z" };

static ImU32 ramp(float s) { // the same as in view.cpp
	static const float at[7] = {0, 0.10f, 0.26f, 0.44f, 0.60f, 0.80f, 1};
	static const float c[7][3] = {{0.60f, 0.66f, 0.74f}, {0.42f, 0.55f, 0.85f}, {0.12f, 0.36f, 1}, {0, 0.82f, 0.95f}, {0.15f, 0.88f, 0.25f}, {1, 0.88f, 0.05f}, {1, 0.13f, 0.06f}};
	int i = 1;
	while(i<6&&s>=at[i]) i++;
	const float t = std::clamp((s-at[i-1])/(at[i]-at[i-1]), 0.0f, 1.0f);
	return ImGui::ColorConvertFloat4ToU32({c[i-1][0]+t*(c[i][0]-c[i-1][0]), c[i-1][1]+t*(c[i][1]-c[i-1][1]), c[i-1][2]+t*(c[i][2]-c[i-1][2]), 1});
}

// View cube in the corner: shows how the camera is turned. Drag it to turn freely, click a side, edge or corner to look from there.
static const float cube_radius = 64;
static ImVec2 cube_point(const Camera& camera, const Viewport& v, Vec3 p) { // p: -1..1
	Vec3 right, up, toward;
	camera.axes(right, up, toward);
	return {v.x+v.w-cube_radius-6+34*dot(p, right), v.y+cube_radius+4-34*dot(p, up)};
}
static bool view_cube(App& app, const Viewport& v, bool draw) { // draws it, or handles clicks; true if the mouse is on it
	ImGuiIO& io = ImGui::GetIO();
	Camera& camera = app.camera;
	ImDrawList* d = ImGui::GetBackgroundDrawList();
	Vec3 right, up, toward;
	camera.axes(right, up, toward);
	const ImVec2 c = cube_point(camera, v, {0, 0, 0});
	const ImVec2 mouse = io.MousePos;
	if(app.drag==App::CUBE&&!draw) {
		app.cube_dragged = app.cube_dragged||hypotf(mouse.x-io.MouseClickedPos[0].x, mouse.y-io.MouseClickedPos[0].y)>4;
		if(app.cube_dragged) camera.orbit(3*io.MouseDelta.x, 3*io.MouseDelta.y);
		else if(ImGui::IsMouseReleased(0)&&length(app.cube_target)>0) camera.look_from(app.cube_target);
		return true;
	}
	const bool near = !io.WantCaptureMouse&&app.drag==App::NONE&&hypotf(mouse.x-c.x, mouse.y-c.y)<cube_radius;
	if(draw) d->AddCircleFilled(c, cube_radius-2, IM_COL32(16, 21, 29, near||app.drag==App::CUBE ? 235 : 190), 48);
	auto unit = [](int axis, float sign) { return Vec3{axis==0 ? sign : 0, axis==1 ? sign : 0, axis==2 ? sign : 0}; };
	Vec3 target;
	bool hit = false;
	string tip;
	Vec3 corner;
	bool on_corner = false;
	for(int k=0; near&&k<8; k++) {
		const Vec3 p = {k&1 ? 1.0f : -1.0f, k&2 ? 1.0f : -1.0f, k&4 ? 1.0f : -1.0f};
		if(dot(p, toward)<0.2f) continue;
		const ImVec2 q = cube_point(camera, v, p);
		if(hypotf(q.x-mouse.x, q.y-mouse.y)<8) { corner = target = p; on_corner = hit = true; tip = "View from this corner"; }
	}
	ImVec2 edge_a, edge_b;
	bool on_edge = false;
	float nearest = 6;
	for(int axis=0; near&&!on_corner&&axis<3; axis++) for(int k=0; k<4; k++) { // edges parallel to this axis
		const Vec3 side1=unit((axis+1)%3, k&1 ? 1 : -1), side2=unit((axis+2)%3, k&2 ? 1 : -1), along=unit(axis, 1);
		if(std::max(dot(side1, toward), dot(side2, toward))<0.02f) continue; // behind the cube
		const ImVec2 a=cube_point(camera, v, side1+side2-along), b=cube_point(camera, v, side1+side2+along);
		const float x=b.x-a.x, y=b.y-a.y, l=x*x+y*y;
		if(l<100) continue; // points at the viewer
		const float t = std::clamp(((mouse.x-a.x)*x+(mouse.y-a.y)*y)/l, 0.0f, 1.0f);
		const float distance = hypotf(mouse.x-a.x-t*x, mouse.y-a.y-t*y);
		if(distance>=nearest) continue;
		nearest = distance;
		edge_a = a;
		edge_b = b;
		target = side1+side2;
		on_edge = hit = true;
		tip = "View from this edge";
	}
	for(int axis=0; axis<3; axis++) for(float sign : {-1.0f, 1.0f}) {
		const Vec3 n = unit(axis, sign);
		const float facing = dot(n, toward);
		if(facing<0.02f) continue;
		const Vec3 a=unit((axis+1)%3, 1), b=unit((axis+2)%3, 1);
		const ImVec2 q[4] = { cube_point(camera, v, n-a-b), cube_point(camera, v, n+a-b), cube_point(camera, v, n+a+b), cube_point(camera, v, n-a+b) };
		bool inside = near&&!on_corner&&!on_edge;
		float turn = 0;
		for(int i=0; i<4; i++) {
			const float side = (q[(i+1)%4].x-q[i].x)*(mouse.y-q[i].y)-(q[(i+1)%4].y-q[i].y)*(mouse.x-q[i].x);
			if(i==0) turn = side;
			else if(side*turn<=0) inside = false;
		}
		const string name = string(sign>0 ? "+" : "-")+axis_names[axis];
		if(inside) {
			const bool there = facing>0.999f; // already looking at this side: turn to the other one
			target = there ? unit(axis, -sign) : n;
			hit = true;
			tip = "View from "+(there ? string(sign>0 ? "-" : "+")+axis_names[axis] : name);
		}
		if(!draw) continue;
		const ImVec4 k = ImGui::ColorConvertU32ToFloat4(axis_colors[axis]);
		const float light = (sign>0 ? 0.62f : 0.36f)*(0.55f+0.45f*facing)+(inside ? 0.25f : 0);
		d->AddConvexPolyFilled(q, 4, ImGui::ColorConvertFloat4ToU32({k.x*light, k.y*light, k.z*light, 1}));
		d->AddPolyline(q, 4, IM_COL32(225, 232, 240, inside ? 255 : 120), ImDrawFlags_Closed, inside ? 2.0f : 1.0f);
		if(facing>0.3f) {
			const ImVec2 z=ImGui::CalcTextSize(name.c_str()), m=cube_point(camera, v, n);
			d->AddText({m.x-0.5f*z.x, m.y-0.5f*z.y}, IM_COL32_WHITE, name.c_str());
		}
	}
	if(draw&&on_edge) d->AddLine(edge_a, edge_b, IM_COL32(255, 210, 90, 255), 5);
	if(draw&&on_corner) d->AddCircleFilled(cube_point(camera, v, corner), 6, IM_COL32(255, 210, 90, 255));
	if(draw&&near) { // below the cube, not on top of it
		ImGui::SetNextWindowPos({v.x+v.w-8, v.y+2*cube_radius+8}, ImGuiCond_Always, {1, 0});
		ImGui::SetTooltip(hit ? "%s\nDrag to turn freely" : "Drag to turn freely", tip.c_str());
	}
	if(!draw&&near&&ImGui::IsMouseClicked(0)) {
		app.drag = App::CUBE;
		app.cube_dragged = false;
		app.cube_target = hit ? target : Vec3();
	}
	return near;
}


static bool xyz(const char* label, Vec3& mm, Vec3 limit, float width) { // three numbers in a row
	ImGui::TextUnformatted(label);
	ImGui::PushID(label);
	bool changed = false;
	float* const v[3] = { &mm.x, &mm.y, &mm.z };
	const float l[3] = { limit.x, limit.y, limit.z };
	const float name=14, field=(width-3*name-2*8)/3;
	for(int i=0; i<3; i++) {
		if(i) ImGui::SameLine(0, 8);
		ImGui::PushID(i);
		ImGui::AlignTextToFramePadding();
		ImGui::PushStyleColor(ImGuiCol_Text, axis_colors[i]);
		ImGui::TextUnformatted(axis_names[i]);
		ImGui::PopStyleColor();
		ImGui::SameLine(0, name-ImGui::CalcTextSize(axis_names[i]).x);
		ImGui::SetNextItemWidth(field);
		changed |= ImGui::DragFloat("##v", v[i], std::max(0.002f*l[i], 0.01f), -l[i], l[i], l[i]<20 ? "%.2f" : "%.1f", ImGuiSliderFlags_AlwaysClamp);
		hint("Click to type a number, or drag left and right.");
		ImGui::PopID();
	}
	ImGui::PopID();
	return changed;
}
static bool choice(const char* label, bool on, float width) { // button that stays pressed
	if(on) ImGui::PushStyleColor(ImGuiCol_Button, ImGui::GetStyleColorVec4(ImGuiCol_ButtonActive));
	const bool pressed = ImGui::Button(label, {width, 0});
	if(on) ImGui::PopStyleColor();
	return pressed;
}
static void gray(const char* text) {
	ImGui::PushStyleColor(ImGuiCol_Text, ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
	ImGui::TextWrapped("%s", text);
	ImGui::PopStyleColor();
}
static const ImU32 series[4] = { IM_COL32(51, 140, 237, 255), IM_COL32(231, 102, 36, 255), IM_COL32(0, 168, 136, 255), IM_COL32(210, 142, 5, 255) }; // checked for color blindness
static float nice_step(float range, int lines) { // 1, 2 or 5 x 10^n
	const float raw=range/lines, p=std::pow(10.0f, std::floor(std::log10(raw))), f=raw/p;
	return p*(f<=1 ? 1 : f<=2 ? 2 : f<=5 ? 5 : 10);
}
static string short_number(float x) { char b[32]; snprintf(b, sizeof(b), "%.4g", x); return b; }
struct Plot { // axes, with the numbers outside
	ImVec2 a, b;
	float w, h;
	ImVec2 operator()(float x, float y) const { return {a.x+(b.x-a.x)*x/w, b.y-(b.y-a.y)*y/h}; }
	void axes(ImDrawList* d) const {
		const ImU32 grid=IM_COL32(255, 255, 255, 22), dim=IM_COL32(150, 165, 185, 255);
		const float sx=nice_step(w, std::max(2, (int)((b.x-a.x)/70))), sy=nice_step(h, std::max(2, (int)((b.y-a.y)/32)));
		for(int i=0; i*sy<=h*1.001f; i++) {
			const ImVec2 p = (*this)(0, i*sy);
			const string s = short_number(i*sy);
			d->AddLine(p, {b.x, p.y}, i ? grid : IM_COL32(255, 255, 255, 70));
			d->AddText({a.x-6-ImGui::CalcTextSize(s.c_str()).x, p.y-8}, dim, s.c_str());
		}
		for(int i=0; i*sx<=w*1.001f; i++) {
			const ImVec2 p = (*this)(i*sx, 0);
			const string s = short_number(i*sx);
			d->AddText({p.x-0.5f*ImGui::CalcTextSize(s.c_str()).x, b.y+4}, dim, s.c_str());
		}
	}
};
static void broken_mark(ImDrawList* d, ImVec2 p, ImU32 c) { d->AddLine({p.x-5, p.y-5}, {p.x+5, p.y+5}, c, 2.5f); d->AddLine({p.x-5, p.y+5}, {p.x+5, p.y-5}, c, 2.5f); }

static void material_chart(const Material& m, float full) { // how it stretches and where it snaps
	const ImU32 text=IM_COL32(225, 232, 240, 255);
	ImGui::TextUnformatted("How it stretches and snaps");
	ImDrawList* d = ImGui::GetWindowDrawList();
	const ImVec2 o = ImGui::GetCursorScreenPos();
	const float height = 190;
	ImGui::InvisibleButton("curve", {full, height});
	const bool over = ImGui::IsItemHovered();
	d->AddText(o, IM_COL32(150, 165, 185, 255), "Stress (MPa)");
	const int count = m.printed ? 2 : 1;
	const Plot p = {{o.x+34, o.y+24}, {o.x+full-8, o.y+height-38}, 112*std::max(m.stretch, count>1 ? m.stretch_z : 0), 1.12f*std::max(m.strength, count>1 ? m.strength_z : 0)};
	p.axes(d);
	const char* const x_name = "Stretched by (%)";
	d->AddText({p.b.x-ImGui::CalcTextSize(x_name).x, o.y+height-18}, IM_COL32(150, 165, 185, 255), x_name);
	for(int z=count-1; z>=0; z--) {
		const float end = z ? m.stretch_z : m.stretch;
		std::vector<ImVec2> line;
		for(int i=0; i<=160; i++) { const float q = i/160.0f, x = end*q*q; line.push_back(p(100*x, stress_at(m, z, x))); } // more points at the steep start
		d->AddPolyline(line.data(), (int)line.size(), series[z], 0, 2);
		broken_mark(d, line.back(), series[z]);
	}
	if(count>1) { // which is which, below the curves
		float x = p.a.x;
		for(int z=0; z<2; z++) {
			const char* const n = z ? "between" : "along";
			d->AddLine({x, o.y+height-10}, {x+14, o.y+height-10}, series[z], 2.5f);
			d->AddText({x+18, o.y+height-18}, text, n);
			x += 28+ImGui::CalcTextSize(n).x;
		}
	}
	const float mx = ImGui::GetIO().MousePos.x;
	if(over&&mx>=p.a.x&&mx<=p.b.x) {
		const float x = p.w*(mx-p.a.x)/(p.b.x-p.a.x);
		d->AddLine({mx, p.a.y}, {mx, p.b.y}, IM_COL32(255, 255, 255, 70));
		string s = "Stretched by "+number(x, 2)+" %";
		for(int z=0; z<count; z++) { const float q = stress_at(m, z, x/100); s += string("\n")+(count<2 ? "" : z ? "Between layers: " : "Along layers: ")+(q>0 ? number(q, 3)+" MPa" : "snapped"); }
		ImGui::SetTooltip("%s", s.c_str());
	}
	gray("Straight: springs back. Flat: stays stretched. x: snaps. The shape in between is estimated from the data sheet values.");
}
static void place_controls(App& app, Patch& p, float full) { // how large the anchor or force is
	const float gap=ImGui::GetStyle().ItemSpacing.x, third=(full-2*gap)/3;
	ImGui::TextUnformatted("Acts on");
	if(choice("Spot", p.kind==Patch::SPOT, third)) p.kind = Patch::SPOT;
	hint("A round area around the point.");
	ImGui::SameLine();
	if(choice("Whole side", p.kind==Patch::FACE, third)) p.kind = Patch::FACE;
	hint("The whole flat surface, for example one that is glued on or stands on the floor.");
	ImGui::SameLine();
	ImGui::BeginDisabled(app.model->features.holes.empty());
	if(choice("Hole", p.kind==Patch::HOLE, third)) {
		const int h = hole_at(app.model->mesh, app.model->features, app.part.mm, p.point);
		if(h>=0) { const Patch old = p; p = app.in_hole(app.model->features.holes[h]); p.radius = old.radius; p.mount = old.mount; p.firm = old.firm; }
	}
	hint("The wall of the nearest round hole: a screw or a pin.");
	ImGui::EndDisabled();
	if(p.kind==Patch::SPOT) slider("Radius", &p.radius, 0.005f*app.part.mm, 0.3f*app.part.mm, "%.1f mm", nullptr, ImGuiSliderFlags_Logarithmic);
	xyz("Position (mm from the middle of the model)", p.point, app.half(), full);
}

static bool springy_mount(const Part& p) { return std::any_of(p.anchors.begin(), p.anchors.end(), [](const Patch& a) { return a.mount!=0; }); }
static void mount_controls(App& app, Patch& p, float full) { // what the anchor is fixed to
	ImGui::TextUnformatted("Held by");
	ImGui::SetNextItemWidth(full);
	if(ImGui::BeginCombo("##mount", mounts[p.mount].name)) {
		for(int m=0; m<mount_count; m++) { if(ImGui::Selectable(mounts[m].name, m==p.mount)) p.mount = m; hint(mounts[m].hint); }
		ImGui::EndCombo();
	}
	hint("A real mount gives a little. That makes the part bend more and takes load off the edge of the anchor.");
	if(mounts[p.mount].kind==Mount::OWN) {
		slider("Stiffness", &p.firm, 0.1f, 10000, "%.3g N/mm\xC2\xB3", nullptr, ImGuiSliderFlags_Logarithmic);
		hint("So many N for every mm that it gives, on every mm\xC2\xB2 of the anchor. Foam tape has about 1, wood 50 to 200, metal 10000.");
	}
	gray(mounts[p.mount].hint);
	if(app.part.anchors.size()>1&&ImGui::Button("The same for all anchors", {full, 0})) for(Patch& q : app.part.anchors) { q.mount = p.mount; q.firm = p.firm; }
}

static const ImU32 yellow = IM_COL32(255, 210, 90, 255);
static constexpr float footer_height = 122;
static string stage_text(const Worker::Status& s) {
	string t = stage_names[s.stage];
	if(s.left()>=0) t += ", about "+std::to_string(std::max(1, (int)std::ceil(s.left())))+" s left";
	else if(s.again) t += ", without graphics card";
	return t;
}
static void footer(App& app, float full) { // always in sight: what the program is doing, and the button to start it
	const float gap = ImGui::GetStyle().ItemSpacing.x;
	ImDrawList* const d = ImGui::GetWindowDrawList();
	const ImVec2 o = ImGui::GetCursorScreenPos();
	d->AddLine({o.x, o.y}, {o.x+full, o.y}, IM_COL32(255, 255, 255, 40));
	ImGui::Dummy({0, 1});
	const Worker::Status s = app.worker.status();
	const bool current = app.current();
	const bool soon = app.automatic&&app.complete()&&!current&&!app.cancelled&&!s.active; // it waits until the mouse is released
	if(s.active||soon) {
		const float bar=full-82-gap, high=36;
		string text, inside;
		float share = s.all;
		bool open_end = false;
		const string clock = number(s.seconds, s.seconds<10 ? 2 : 3)+" s";
		if(soon) { text = "Starts when you let go"; share = 0; }
		else if(!s.pull) { text = stage_text(s); inside = std::to_string((int)(100*share))+" %   "+clock; }
		else {
			const Stretch* const t = app.comparing ? (app.comparing_weak ? app.weak : app.full) ? &(app.comparing_weak ? app.weak : app.full)->stretch : nullptr : app.pulled&&app.pulled->model==app.pull_model&&!app.pull_done ? &app.pulled->stretch : nullptr;
			if(!t||t->steps.size()<2) { text = "Break test: "+string(s.stage==DIVIDING||s.stage==PREPARING ? "preparing" : "first step"); open_end = share>=0.98f; inside = open_end ? clock : std::to_string((int)(100*share))+" %   "+clock; }
			else {
				text = string(app.comparing ? app.comparing_weak ? "Bad layers" : "100 % filled" : app.pull_fresh() ? "Break test" : "Old settings")+", step "+std::to_string(t->steps.size()-1)+": "+weight_text(t->steps.back().load*App::total(app.pulled->part), 3)+", "+number(t->steps.back().move, 3)+" mm";
				open_end = t->crack_move>0; // how it goes on after the first crack is anybody's guess
				share = t->most;
				inside = open_end ? "cracked, tearing on   "+clock : std::to_string((int)(100*std::min(share, 0.99f)))+" % of breaking   "+clock;
			}
		}
		share = std::min(share, 0.99f);
		ImGui::TextUnformatted(text.c_str());
		const ImVec2 a = ImGui::GetCursorScreenPos(), b = {a.x+bar, a.y+high};
		d->AddRectFilled(a, b, ImGui::GetColorU32(ImGuiCol_FrameBg), 5);
		d->PushClipRect(a, b, true);
		if(open_end) { const float x = a.x+(bar+70)*(float)std::fmod(0.5*s.seconds, 1.0)-70; d->AddRectFilled({x, a.y}, {x+70, b.y}, IM_COL32(40, 107, 158, 255), 5); }
		else if(share>0) d->AddRectFilled(a, {a.x+std::max(10.0f, share*bar), b.y}, IM_COL32(40, 107, 158, 255), 5);
		const ImVec2 z = ImGui::CalcTextSize(inside.c_str());
		d->AddText({a.x+0.5f*(bar-z.x), a.y+0.5f*(high-z.y)}, IM_COL32(240, 245, 250, 255), inside.c_str());
		d->PopClipRect();
		ImGui::InvisibleButton("bar", {bar, high});
		hint(s.pull ? "How far the most stretched place is from breaking. The end isn't known in advance." : "The bar follows the real work: while solving, how far the error has fallen.");
		ImGui::SameLine();
		ImGui::BeginDisabled(!s.active);
		if(ImGui::Button("Cancel", {82, high})) app.cancel();
		ImGui::EndDisabled();
	} else {
		const bool needed = app.complete()&&!current;
		const bool failed = current&&!app.shown->result.ok;
		const char* const text = !app.complete() ? "Add an anchor and a force first" : failed ? "It can't be calculated like this" : current ? "The result is up to date"
			: app.cancelled ? "Cancelled - press Calculate" : app.old_result() ? "Settings changed - press Calculate" : "Press Calculate to see the load";
		ImGui::PushStyleColor(ImGuiCol_Text, needed||failed ? yellow : ImGui::GetColorU32(ImGuiCol_TextDisabled));
		ImGui::TextUnformatted(text);
		ImGui::PopStyleColor();
		ImGui::BeginDisabled(!needed);
		if(needed) { ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.16f, 0.48f, 0.72f, 1)); ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.20f, 0.57f, 0.84f, 1)); }
		if(ImGui::Button("Calculate", {full, 36})) app.calculate();
		if(needed) ImGui::PopStyleColor(2);
		ImGui::EndDisabled();
		if(ImGui::IsItemHovered(ImGuiHoveredFlags_DelayNormal|ImGuiHoveredFlags_AllowWhenDisabled)) ImGui::SetTooltip("Shortcut: F5");
	}
	bool automatic = app.automatic;
	if(ImGui::Checkbox("Calculate on every change", &automatic)) app.set_automatic(automatic);
	hint("Off: change as much as you like, then press Calculate or F5.\nThe program remembers this setting.");
}

static void panel(App& app, float width, float height) {
	Part& part = app.part;
	ImGui::SetNextWindowPos({0, 0});
	ImGui::SetNextWindowSize({width, height});
	ImGui::Begin("panel", nullptr, ImGuiWindowFlags_NoTitleBar|ImGuiWindowFlags_NoScrollbar|ImGuiWindowFlags_NoScrollWithMouse|ImGuiWindowFlags_NoResize|ImGuiWindowFlags_NoMove|ImGuiWindowFlags_NoCollapse|ImGuiWindowFlags_NoSavedSettings);
	const float gap = ImGui::GetStyle().ItemSpacing.x;
	float full=ImGui::GetContentRegionAvail().x, half=(full-gap)/2;

	if(ImGui::Button("Open 3D model...", {full, 36})) app.show_file_dialog();
	hint("STL, OBJ, GLB, glTF, or G-code from your slicer (.gcode, .gcode.3mf): then the real lines are used.\nYou can also drop a file on the window.");
	ImGui::SetNextItemWidth(half);
	if(ImGui::BeginCombo("##examples", "Examples")) {
		for(int i=0; i<SHAPE_COUNT; i++) if(ImGui::Selectable(shape_names[i])) app.load_shape((Shape)i);
		ImGui::EndCombo();
	}
	ImGui::SameLine();
	ImGui::SetNextItemWidth(half);
	if(ImGui::Combo("##up", &app.up_axis, "Z is up\0Y is up\0")&&!app.model_path.empty()) { const string p=app.model_path; app.open(p); }
	hint("Which direction is up in STL and OBJ files. Change it if your model lies on its side.");
	if(ImGui::Button("Save setup...", {half, 0})||app.want_save) {
		app.want_save = false;
		const string name = !app.setup_name.empty() ? app.setup_name : std::filesystem::path(app.model->mesh.name).stem().string();
		snprintf(app.name_input, sizeof(app.name_input), "%s", name.c_str());
		ImGui::OpenPopup("save");
	}
	hint("Keeps the model, anchors, forces, all settings and the view. Ctrl+S");
	if(ImGui::BeginPopup("save")) {
		ImGui::TextUnformatted("Name of this setup");
		if(ImGui::IsWindowAppearing()) ImGui::SetKeyboardFocusHere();
		ImGui::SetNextItemWidth(300);
		bool ok = ImGui::InputText("##name", app.name_input, sizeof(app.name_input), ImGuiInputTextFlags_EnterReturnsTrue|ImGuiInputTextFlags_AutoSelectAll);
		std::error_code ec;
		const bool exists = app.name_input[0]&&std::filesystem::exists(app.setup_path(app.name_input), ec);
		ok |= ImGui::Button(exists ? "Replace the existing one" : "Save");
		ImGui::SameLine();
		const bool cancel = ImGui::Button("Cancel");
		if(ok) app.save(app.name_input);
		if(ok||cancel) ImGui::CloseCurrentPopup();
		ImGui::EndPopup();
	}
	ImGui::SameLine();
	ImGui::SetNextItemWidth(half);
	if(ImGui::BeginCombo("##setups", "Open setup")) {
		namespace fs = std::filesystem;
		std::vector<std::pair<fs::file_time_type, fs::path>> files;
		std::error_code ec;
		for(fs::directory_iterator i(app.setup_dir, ec), end; !ec&&i!=end; i.increment(ec)) {
			std::error_code e;
			if(i->path().extension()==".strength") files.push_back({i->last_write_time(e), i->path()});
		}
		std::sort(files.begin(), files.end(), [](const auto& a, const auto& b) { return a.first>b.first; }); // newest first
		for(const auto& f : files) if(ImGui::Selectable(f.second.stem().c_str(), f.second.stem()==app.setup_name)) { app.open_setup(f.second.string()); break; }
		if(files.empty()) ImGui::TextDisabled("Nothing saved yet");
		ImGui::EndCombo();
	}
	ImGui::TextDisabled("%s", app.setup_name.empty() ? app.model->mesh.name.c_str() : (app.setup_name+"  ("+app.model->mesh.name+")").c_str());

	auto tab = [&](const char* name, App::Tab id) {
		ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {5, 5});
		ImGui::PushStyleVar(ImGuiStyleVar_ItemInnerSpacing, {3, 4});
		const bool open = ImGui::BeginTabItem(name, nullptr, app.show_tab==id ? ImGuiTabItemFlags_SetSelected : 0);
		ImGui::PopStyleVar(2);
		if(!open) return false;
		if(app.show_tab==id) app.show_tab = App::NO_TAB;
		if(app.tab!=id&&app.show_tab==App::NO_TAB&&(app.placing==App::BED||app.placing==App::FLOOR)) app.placing = App::NOTHING;
		if(app.tab!=id&&app.show_tab==App::NO_TAB&&app.placing!=App::NOTHING&&((id==App::ANCHORS)!=(app.placing==App::ANCHOR)||(id==App::FORCES)!=(app.placing==App::FORCE))) app.placing = App::NOTHING;
		app.tab = id;
		ImGui::BeginChild("content", {0, height-footer_height-ImGui::GetCursorScreenPos().y});
		full = ImGui::GetContentRegionAvail().x; // the scrollbar takes some space
		half = (full-gap)/2;
		return true;
	};
	auto end_tab = [] { ImGui::EndChild(); ImGui::EndTabItem(); };
	auto pick_one = [&](const char* name, int count, int& selected) {
		selected = std::clamp(selected, 0, std::max(count-1, 0));
		for(int i=0; i<count; i++) {
			if(i%3) ImGui::SameLine();
			if(choice((string(name)+" "+std::to_string(i+1)).c_str(), i==selected, (full-2*gap)/3)) selected = i;
		}
	};
	ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {5, 5});
	ImGui::PushStyleVar(ImGuiStyleVar_ItemInnerSpacing, {3, 4});
	const bool tabs = ImGui::BeginTabBar("tabs");
	ImGui::PopStyleVar(2);
	if(tabs) {
	if(tab("Anchors", App::ANCHORS)) {
		if(choice(app.placing==App::ANCHOR ? "Click the model..." : "Add anchor", app.placing==App::ANCHOR, full)) app.placing = app.placing==App::ANCHOR ? App::NOTHING : App::ANCHOR;
		hint("Then click the place on the model that is held: a side, a screw hole or any spot.");
		if(part.anchors.empty()) gray("Anchors are the places that can't move: screws, a glued side, the part of the model that is clamped. Click a + on a screw hole, or press \"Add anchor\" and click the model.");
		else {
			pick_one("Anchor", (int)part.anchors.size(), app.anchor);
			place_controls(app, part.anchors[app.anchor], full);
			if(ImGui::Button("Delete anchor", {full, 0})) part.anchors.erase(part.anchors.begin()+app.anchor);
			mount_controls(app, part.anchors[app.anchor], full);
			gray("Drag an anchor to move it. It never comes loose: the program doesn't check if the screw, the glue or the wall holds.");
		}
		end_tab();
	}
	if(tab("Forces", App::FORCES)) {
		if(choice(app.placing==App::FORCE ? "Click the model..." : "Add force", app.placing==App::FORCE, full)) app.placing = app.placing==App::FORCE ? App::NOTHING : App::FORCE;
		hint("Then click the place on the model where something pushes or pulls.");
		if(part.forces.empty()) gray("Press \"Add force\" and click the model where something hangs, stands, pushes or pulls.");
		else {
			pick_one("Force", (int)part.forces.size(), app.force);
			Force& f = part.forces[app.force];
			float kg = f.newton/gravity;
			char b[64];
			snprintf(b, sizeof(b), "%%.3g kg  (%.3g N)", f.newton);
			if(slider("How much", &kg, 0.01f, 2000, b, "The weight that hangs or stands there. Ctrl+click to type a number.", ImGuiSliderFlags_Logarithmic|ImGuiSliderFlags_NoRoundToFormat)) f.newton = kg*gravity;
			const float out = dot(f.direction(), f.place.normal);
			if(choice("Pull", out>0.02f, half)&&!(out>0.02f)) f.aim(out<-0.02f ? -1.0f*f.direction() : f.place.normal);
			hint("Away from the surface.");
			ImGui::SameLine();
			if(choice("Push", out<-0.02f, half)&&!(out<-0.02f)) f.aim(out>0.02f ? -1.0f*f.direction() : -1.0f*f.place.normal);
			hint("Against the surface.");
			ImGui::TextUnformatted("Direction");
			static const char* const sides[] = { "-X", "+X", "-Y", "+Y", "Down", "Up" };
			for(int i=0; i<6; i++) {
				if(i) ImGui::SameLine(0, 4);
				const Vec3 d = {i<2 ? 2*i-1.0f : 0, i/2==1 ? 2*i-5.0f : 0, i>3 ? 2*i-9.0f : 0};
				if(choice(sides[i], dot(f.direction(), d)>0.9999f, (full-5*4)/6)) f.aim(d);
			}
			if(ImGui::Button("Straight in", {half, 0})) f.aim(-1.0f*f.place.normal);
			hint("Straight into the surface.");
			ImGui::SameLine();
			if(ImGui::Button("Straight out", {half, 0})) f.aim(f.place.normal);
			hint("Straight away from the surface.");
			slider("Turn (around Z)", &f.turn, -180, 180, "%.0f deg");
			slider("Tilt (up)", &f.tilt, -90, 90, "%.0f deg");
			place_controls(app, f.place, full);
			if(ImGui::Button("Delete force", {full, 0})) part.forces.erase(part.forces.begin()+app.force);
			gray("Drag the foot of an arrow to move it, the other end to turn it. Ctrl: no snapping.");
		}
		end_tab();
	}
	if(tab("Material", App::MATERIAL)) {
		Material& m = part.material;
		ImGui::SetNextItemWidth(-1);
		if(ImGui::BeginCombo("##material", m.name)) {
			for(int i=0; i<material_count; i++) {
				if(i==0||group_of(i)!=group_of(i-1)) ImGui::TextDisabled("%s", material_groups[group_of(i)]);
				ImGui::PushID(i);
				if(ImGui::Selectable(materials[i].name, !strcmp(m.name, materials[i].name))) m = materials[i];
				ImGui::PopID();
			}
			ImGui::EndCombo();
		}
		if(m.printed) {
			if(app.model->gcode) {
				bool use = part.printed!=nullptr;
				if(ImGui::Checkbox("Use the lines in the G-code", &use)) { part.printed = use ? app.model->gcode : nullptr; if(use) part.layers = {0, 0, 1}; }
				hint("Walls, infill and layer direction as they were sliced. Turn it off to try other values.");
				const GCode& g = *app.model->gcode;
				string s = std::to_string(g.layers)+" layers of "+number(g.layer, 2)+" mm";
				if(g.walls>0) s += ", "+std::to_string(g.walls)+" walls";
				if(g.infill>=0) s += ", "+number(100*g.infill, 2)+" % infill";
				if(!g.pattern.empty()) s += ", "+g.pattern;
				gray((s+(g.slicer.empty() ? "" : "  ("+g.slicer+")")).c_str());
				if(part.printed) {
					if(choice("Real pockets", part.pockets, half)) part.pockets = true;
					hint("Every line with the empty space next to it. Shows if the infill is enough. For parts up to about 7 cm.");
					ImGui::SameLine();
					if(choice("Averaged infill", !part.pockets, half)) part.pockets = false;
					hint("Walls as printed, the infill as an even, softer material. For large parts.");
				}
			}
			ImGui::BeginDisabled(part.printed!=nullptr);
			ImGui::TextUnformatted("Layers are stacked along");
			hint("Prints are weaker between the layers. Choose the direction that pointed up on the printer.");
			const Vec3 up = app.layers_shown();
			for(int a=0; a<3; a++) {
				const Vec3 e = {a==0 ? 1.0f : 0, a==1 ? 1.0f : 0, a==2 ? 1.0f : 0};
				if(a) ImGui::SameLine();
				if(choice(axis_names[a], fabsf(dot(up, e))>0.9998f, (full-2*gap)/3)) app.set_layers(e);
				hint("The direction that pointed up on the printer. The lines on the model show the layers.");
			}
			{ // any other direction
				const float d = 3.14159265f/180;
				auto from = [&] { return Vec3{sinf(app.layer_tilt*d)*cosf(app.layer_turn*d), sinf(app.layer_tilt*d)*sinf(app.layer_turn*d), cosf(app.layer_tilt*d)}; };
				if(fabsf(dot(from(), up))<0.999999f) {
					const Vec3 v = up.z<-1e-4f ? -1.0f*up : up;
					app.layer_tilt = acosf(std::clamp(v.z, -1.0f, 1.0f))/d;
					if(hypotf(v.x, v.y)>1e-3f) app.layer_turn = atan2f(v.y, v.x)/d;
				}
				ImGui::SetNextItemWidth(half);
				bool c = ImGui::SliderFloat("##tilt", &app.layer_tilt, 0, 90, "Tilt %.0f deg", ImGuiSliderFlags_AlwaysClamp);
				hint("How far the layers are tilted. 0: flat on the ground, 90: upright. Ctrl+click to type a number.");
				ImGui::SameLine();
				ImGui::SetNextItemWidth(half);
				c |= ImGui::SliderFloat("##around", &app.layer_turn, -180, 180, "Turn %.0f deg", ImGuiSliderFlags_AlwaysClamp);
				hint("To which side they are tilted.");
				if(c) app.set_layers(from());
				if(choice(app.placing==App::BED ? "Click the model..." : "Click the side that was on the bed", app.placing==App::BED, full)) app.placing = app.placing==App::BED ? App::NOTHING : App::BED;
				hint("Then click the side of the model that lay on the printer.");
			}
			float percent = 100*part.infill;
			if(slider("Infill", &percent, 5, 100, "%.0f %%", "How much of the inside is filled.")) part.infill = percent/100;
			ImGui::BeginDisabled(part.infill>=0.995f);
			ImGui::TextUnformatted("Pattern of the infill");
			hint("Grid is stiff along its lines, but gives way easily when it is pulled at an angle to them. Cubic and gyroid are more even. The lines are taken at 45 degrees, as slicers draw them.");
			ImGui::SetNextItemWidth(full);
			if(ImGui::BeginCombo("##pattern", pattern_names[part.pattern])) {
				for(int i=0; i<PATTERN_COUNT; i++) if(ImGui::Selectable(pattern_names[i], i==part.pattern)) part.pattern = i;
				ImGui::EndCombo();
			}
			int walls = std::max(1, (int)std::lround(part.wall/part.line));
			ImGui::TextUnformatted("Walls");
			hint("Of the solid shell around the infill. Top and bottom get the same thickness.");
			ImGui::SetNextItemWidth(half);
			if(ImGui::SliderInt("##walls", &walls, 1, 10, walls==1 ? "%d wall" : "%d walls", ImGuiSliderFlags_AlwaysClamp)) part.wall = walls*part.line;
			hint("More walls help more than more infill.");
			ImGui::SameLine();
			ImGui::SetNextItemWidth(half);
			if(ImGui::SliderFloat("##line", &part.line, 0.2f, 1.2f, "x %.2f mm", ImGuiSliderFlags_AlwaysClamp)) part.wall = walls*part.line;
			hint("Width of a printed line: about 0.45 mm with a 0.4 mm nozzle.");
			ImGui::EndDisabled();
			ImGui::EndDisabled();
			ImGui::BeginDisabled(part.printed!=nullptr);
			ImGui::TextUnformatted("Layer height");
			hint("For the lines on the model. It doesn't change the result: how well the layers stick is a value of the material.");
			for(int i=0; i<3; i++) {
				static const float heights[3] = {0.1f, 0.2f, 0.3f};
				static const char* const names[3] = {"0.1", "0.2", "0.3"};
				if(choice(names[i], fabsf(part.layer-heights[i])<0.001f, (half-2*4)/3)) part.layer = heights[i];
				ImGui::SameLine(0, i<2 ? 4 : gap);
			}
			ImGui::SetNextItemWidth(half);
			ImGui::SliderFloat("##layer", &part.layer, 0.04f, 0.6f, "%.2f mm", ImGuiSliderFlags_AlwaysClamp);
			hint("Ctrl+click to type a number");
			ImGui::EndDisabled();
			ImGui::Checkbox("Show layer lines", &app.show_layers);
			hint("From far away only every 5th or 25th line is drawn.");
		} else gray("Metal counts as broken when it starts to bend for good.");
		ImGui::Spacing();
		material_chart(m, full);
		if(ImGui::CollapsingHeader("Own values")) {
			bool c = slider("Strength", &m.strength, 1, 1000, "%.0f MPa", "Tensile strength along the layers, from the data sheet.", ImGuiSliderFlags_Logarithmic);
			if(m.printed) c |= slider("Strength between layers", &m.strength_z, 1, 1000, "%.0f MPa", "Tensile strength in Z direction, from the data sheet.", ImGuiSliderFlags_Logarithmic);
			else m.strength_z = m.strength;
			c |= slider("Stiffness", &m.stiffness, 1, 250000, "%.0f MPa", "Young's modulus along the layers.", ImGuiSliderFlags_Logarithmic);
			if(m.printed) c |= slider("Stiffness across layers", &m.stiffness_z, 1, 250000, "%.0f MPa", "Young's modulus in Z direction.", ImGuiSliderFlags_Logarithmic);
			else m.stiffness_z = m.stiffness;
			float longer = 100*m.stretch, longer_z = 100*m.stretch_z;
			if(slider("Stretches before it breaks", &longer, 0.5f, 800, "%.3g %%", "Elongation at break along the layers.", ImGuiSliderFlags_Logarithmic)) { m.stretch = longer/100; c = true; }
			if(!m.printed) m.stretch_z = m.stretch;
			else if(slider("Stretches between layers", &longer_z, 0.5f, 800, "%.3g %%", "Elongation at break in Z direction.", ImGuiSliderFlags_Logarithmic)) { m.stretch_z = longer_z/100; c = true; }
			c |= slider("Density", &m.density, 0.1f, 20, "%.2f g/cm3", nullptr, ImGuiSliderFlags_Logarithmic);
			if(c) m.name = "Custom";
			m.stiffness_z = std::clamp(m.stiffness_z, 0.3f*m.stiffness, 1.5f*m.stiffness);
		}
		gray(m.printed ? "Values are from test bars that were printed well. Wet filament, a cold printer or bad layer bonding make a part much weaker."
		               : "Usual values for this metal. Threads and welds are not included.");
		end_tab();
	}
	if(tab("Test", App::TEST)) {
		const bool possible = !part.anchors.empty()&&!part.forces.empty();
		gray("Pulls the part farther and farther until it breaks. Shows how much it bends first, and what it holds at most.");
		if(possible) {
			ImGui::TextUnformatted(part.forces.size()>1 ? "The forces" : "The force");
			const float out = dot(part.forces[0].direction(), part.forces[0].place.normal);
			auto turn = [&] { for(Force& f : part.forces) f.aim(-1.0f*f.direction()); };
			if(choice("Pull", out>0.02f, half)&&out<-0.02f) turn();
			hint("Turns every force around.");
			ImGui::SameLine();
			if(choice("Push", out<-0.02f, half)&&out>0.02f) turn();
			hint("Turns every force around. Layers that are pressed together don't split.");
		}
		ImGui::BeginDisabled(!possible);
		if(app.pull_done&&!app.comparing) { if(ImGui::Button("Test until it breaks", {full, 36})) app.start_pull(); }
		else if(ImGui::Button("Stop", {full, 36})) app.cancel();
		ImGui::EndDisabled();
		if(!possible) gray("Add an anchor and a force first.");
		if(app.can_weaken()&&!app.comparing&&!app.weak_test()) {
			if(ImGui::Button("Compare with badly stuck layers", {full, 0})) app.start_weaken();
			hint("Breaks the same part once more, with layers that stick together as badly as in the worst tenth of tested filaments. Real prints are usually somewhere in between.");
		}
		if(app.can_compare()&&!app.comparing&&!app.full_test()) {
			if(ImGui::Button("Compare with 100 % filled", {full, 0})) app.start_compare();
			hint("Breaks the same part once more, but out of solid plastic. Shows what more infill can bring at best.");
		}
		if(app.pull_fresh()) {
			const auto& s = app.pulled->stretch.steps;
			if(ImGui::Button(app.playing ? "Pause" : "Play", {half, 0})) { app.playing = !app.playing; app.follow = false; if(app.pull_at>=s.size()-1.01f) app.pull_at = 1; }
			ImGui::SameLine();
			if(choice("Color: % of breaking", app.to_breaking, half)) app.to_breaking = !app.to_breaking;
			hint("On: red is where it breaks. Off: red is the place that is stretched most right now.");
			if(slider("Moment", &app.pull_at, 1, (float)s.size()-1, "%.0f", "You can also drag in the graph.")) { app.follow = app.playing = false; }
		}
		if((!app.curves.empty()||(app.pull_old()&&app.pull_done))&&ImGui::Button("Forget earlier curves", {full, 0})) { app.curves.clear(); if(app.pull_old()&&app.pull_done) app.pulled.reset(); }
		gray("To compare, change the material, the layers or the infill and test again: the last curves stay in the graph.");
		gray("Black: broken. The force is spread over its place and keeps its direction. Impacts, heat and years of load are not included.");
		end_tab();
	}
	if(tab("Model", App::MODEL)) {
		float mm = part.mm;
		ImGui::TextUnformatted("Real length (longest side)");
		ImGui::SetNextItemWidth(-1);
		ImGui::InputFloat("##size", &mm, 0, 0, "%.4g mm");
		if(ImGui::IsItemDeactivatedAfterEdit()&&mm>0) app.resize(std::clamp(mm, 0.1f, 1e5f));
		hint("Files rarely say how big the object really is. Most are in mm.");
		const Vec3 h = app.half();
		ImGui::TextDisabled("%s x %s x %s mm", number(2*h.x, 4).c_str(), number(2*h.y, 4).c_str(), number(2*h.z, 4).c_str());
		const char* const before = app.fresh() ? "" : ", before the change";
		if(const Result* r = app.result()) ImGui::TextDisabled("Weight: %s g%s", number(r->grams, 3).c_str(), before);
		ImGui::Spacing();
		ImGui::TextUnformatted("Turn the model");
		hint("Anchors, forces and layers stay at their places on the model. Forces keep pointing the same way, for example down.");
		{
			float* const angle[3] = {&app.wanted_angles.x, &app.wanted_angles.y, &app.wanted_angles.z};
			for(int a=0; a<3; a++) {
				ImGui::PushID(a);
				ImGui::SetNextItemWidth(full-2*(46+gap));
				ImGui::SliderFloat("##angle", angle[a], -180, 180, (string("around ")+axis_names[a]+"  %.0f deg").c_str(), ImGuiSliderFlags_AlwaysClamp);
				hint("Ctrl+click to type a number");
				Vec3 quarter;
				(a==0 ? quarter.x : a==1 ? quarter.y : quarter.z) = 90;
				const Mat3 q = rotation(quarter.x, quarter.y, quarter.z);
				ImGui::SameLine();
				if(ImGui::Button("-90", {46, 0})) app.turn_by(q.back());
				ImGui::SameLine();
				if(ImGui::Button("+90", {46, 0})) app.turn_by(q);
				ImGui::PopID();
			}
			const Vec3 w=app.wanted_angles, n=app.model->angles;
			if((w.x!=n.x||w.y!=n.y||w.z!=n.z)&&(app.model->mesh.triangles()<60000||!ImGui::IsMouseDown(0))) app.turn_model(w);
			if(choice(app.placing==App::FLOOR ? "Click the model..." : "Lay a side down", app.placing==App::FLOOR, half)) app.placing = app.placing==App::FLOOR ? App::NOTHING : App::FLOOR;
			hint("Then click the side of the model that should be at the bottom.");
			ImGui::SameLine();
			if(ImGui::Button("As in the file", {half, 0})) app.turn_model({});
		}
		ImGui::Spacing();
		ImGui::TextUnformatted("Detail");
		for(int i=0; i<detail_count; i++) {
			if(i) ImGui::SameLine();
			if(choice(details[i].name, part.detail==i, (full-(detail_count-1)*gap)/detail_count)) part.detail = i;
			hint(details[i].hint);
		}
		if(const Result* r = app.result()) {
			ImGui::TextDisabled("%zu cells of %s mm%s\n%s s on the %s", r->cells, number(std::cbrt(r->cell.x*r->cell.y*r->cell.z), 2).c_str(), before, number(r->seconds, 2).c_str(), part.gpu&&r->device!="processor" ? "graphics card" : "processor");
			if(r->cells_across<1000) ImGui::TextDisabled("%.0f cells thick at the weakest spot", r->cells_across);
		}
		gray("The part is calculated as small blocks. Small roundings and grooves need at least 4 of them, otherwise the load there comes out up to half too low.");
		gray("At perfectly sharp inner corners, finer blocks always give an earlier first damage. Compare parts with the same detail.");
		ImGui::Checkbox("Check if it folds sideways", &part.folding);
		hint("Long thin parts that are pushed bow out sideways long before they break. Takes a bit longer.\nWith infill, only folding of the whole part is seen, not of the thin walls inside.");
		ImGui::Checkbox("Use the graphics card", &part.gpu);
		end_tab();
	}
	if(tab("View", App::VIEW)) {
		ImGui::TextUnformatted("Colors");
		const float third = (full-2*gap)/3;
		if(choice("Load", !app.by_bending&&!app.fold_shape(), third)) app.by_bending = app.by_folding = false;
		hint("How much of its strength the material needs at every spot.");
		ImGui::SameLine();
		if(choice("Bending", app.by_bending&&!app.fold_shape(), third)) { app.by_bending = true; app.by_folding = false; }
		hint("How far every spot moves.");
		ImGui::SameLine();
		ImGui::BeginDisabled(!app.can_show_folding());
		if(choice("Folding", app.fold_shape()!=nullptr, third)) app.by_folding = true;
		ImGui::EndDisabled();
		hint(app.can_show_folding() ? "The shape in which it folds sideways when the load gets too high. It can go to either side." : "This part breaks long before it would fold sideways.");
		ImGui::BeginDisabled(app.by_bending||app.fold_shape());
		ImGui::TextUnformatted("Red means");
		if(choice("Weakest spot", !app.to_breaking, half)) app.to_breaking = false;
		hint("Shows where most of the force goes, also when it is far from breaking.");
		ImGui::SameLine();
		if(choice("Breaking", app.to_breaking, half)) app.to_breaking = true;
		hint("Red only where it breaks. All blue: far from breaking.");
		ImGui::EndDisabled();
		slider("Exaggerate bending", &app.exaggerate, 0, 3, "%.1f x", "Only for the picture. 0 shows the part as it is.");
		ImGui::Checkbox("Cut open", &app.cut);
		hint("Look at the load inside of the part.");
		ImGui::BeginDisabled(!app.cut);
		for(int a=0; a<3; a++) {
			if(a) ImGui::SameLine();
			if(choice((string(axis_names[a])+"##cut").c_str(), app.cut_axis==a, (full-2*gap)/3)) app.cut_axis = a;
		}
		slider("Position of the cut", &app.cut_at, -0.499f, 0.499f, "%.3f");
		ImGui::EndDisabled();
		ImGui::Checkbox("Show grid cells", &app.cells);
		hint("The blocks the calculation really uses.");
		if(app.model->gcode) {
			ImGui::Checkbox("Show the printed lines", &app.lines);
			hint("Every line of the G-code, colored by its load.");
			ImGui::BeginDisabled(!app.lines);
			slider("Up to this height", &app.lines_top, 0, 1, "%.3f", "Take layers off to see the infill.");
			ImGui::EndDisabled();
		}
		ImGui::Checkbox("Show axes", &app.show_axes);
		if(ImGui::Button("Reset view", {half, 0})) app.camera.reset();
		ImGui::SameLine();
		if(ImGui::Button("Save picture", {half, 0})) app.want_shot = true;
		hint("Into the folder \"pictures\" next to the program.");
		end_tab();
	}
	ImGui::EndTabBar();
	}
	ImGui::SetCursorPosY(height-footer_height+4);
	footer(app, width-2*ImGui::GetStyle().WindowPadding.x);
	ImGui::End();
}

static float distance_to_line(ImVec2 p, ImVec2 a, ImVec2 b) {
	const float x=b.x-a.x, y=b.y-a.y, l=x*x+y*y, t=l>0 ? std::clamp(((p.x-a.x)*x+(p.y-a.y)*y)/l, 0.0f, 1.0f) : 0;
	return hypotf(p.x-a.x-t*x, p.y-a.y-t*y);
}
static bool on_screen(const App& app, Vec3 p, ImVec2& q) { return app.camera.project(p, q.x, q.y); }
static bool show_places(const App& app) { return app.tab==App::ANCHORS||app.tab==App::FORCES; } // the + on free holes

static void label(ImDrawList* d, ImVec2 at, const string& text, ImU32 color, ImU32 back=IM_COL32(16, 21, 29, 215)) {
	const ImVec2 z = ImGui::CalcTextSize(text.c_str());
	d->AddRectFilled({at.x-6, at.y-3}, {at.x+z.x+6, at.y+z.y+3}, back, 5);
	d->AddText(at, color, text.c_str());
}

static constexpr float chart_height = 250;
static bool chart_on(const App& app) { return app.tab==App::TEST&&(app.pull_fresh()||app.pull_old()||!app.curves.empty()||!app.pull_done); }
static ImVec4 chart_box(const App& app, const Viewport& v) { // left, top, right, bottom; empty if there is nothing to show
	if(!chart_on(app)) return {0, 0, 0, 0};
	const float w = std::min(v.w-32, 860.0f);
	return {v.x+16, v.y+v.h+4, v.x+16+w, v.y+v.h+chart_height-12}; // below the 3D view
}
static void pull_chart(App& app, const Viewport& v) {
	const ImVec4 box = chart_box(app, v);
	if(box.z<=box.x) return;
	ImDrawList* d = ImGui::GetBackgroundDrawList();
	const ImVec2 mouse = ImGui::GetIO().MousePos;
	const ImU32 text=IM_COL32(225, 232, 240, 255), dim=IM_COL32(150, 165, 185, 255);
	d->AddRectFilled({box.x, box.y}, {box.z, box.w}, IM_COL32(16, 21, 29, 235), 8);
	std::vector<App::Curve> all = app.curves;
	const bool now = app.pull_fresh();
	if(now||app.pull_old()) all.push_back(App::curve_of(*app.pulled, app.pull_color));
	float w=1e-6f, h=1e-6f;
	for(const auto& c : all) for(const auto& q : c.at) { w = std::max(w, q.first); h = std::max(h, q.second/gravity); }
	const float unit = h<1 ? 1000 : 1;
	const Plot p = {{box.x+52, box.y+34}, {box.z-22, box.w-42}, 1.06f*w, 1.15f*h*unit};
	d->AddText({box.x+12, box.y+9}, dim, unit>1 ? "Load (g)" : "Load (kg)");
	const char* const x_name = springy_mount(app.pulled ? app.pulled->part : app.part) ? "Moved without the mount (mm)" : "Moved (mm)";
	d->AddText({p.b.x-ImGui::CalcTextSize(x_name).x, box.w-20}, dim, x_name);
	if(all.empty()) { d->AddText({p.a.x+10, p.a.y+10}, dim, "The curve grows here..."); return; }
	p.axes(d);
	float legend = box.x+100;
	for(size_t i=0; i<all.size(); i++) {
		const auto& c = all[i];
		std::vector<ImVec2> line;
		for(const auto& q : c.at) line.push_back(p(q.first, q.second/gravity*unit));
		d->AddPolyline(line.data(), (int)line.size(), series[c.color], 0, now&&i+1==all.size() ? 3.0f : 2.0f);
		if(c.snapped) broken_mark(d, line.back(), series[c.color]);
		d->AddLine({legend, box.y+17}, {legend+16, box.y+17}, series[c.color], 3);
		d->AddText({legend+21, box.y+9}, text, c.name.c_str());
		legend += 38+ImGui::CalcTextSize(c.name.c_str()).x;
	}
	if(!now) return;
	// what happens on the newest curve
	const Stretch& s = app.pulled->stretch;
	const float N = (float)App::total(app.pulled->part)/gravity*unit;
	auto mark = [&](float move, float load, const char* what, float dy) {
		const ImVec2 q = p(move, load*N);
		const float width = ImGui::CalcTextSize(what).x;
		d->AddCircleFilled(q, 6, IM_COL32(16, 21, 29, 255));
		d->AddCircleFilled(q, 4, series[app.pull_color]);
		d->AddText({std::clamp(q.x-0.5f*width, p.a.x+4, p.b.x-width), q.y+dy}, text, what);
	};
	if(s.give_load>0&&!(s.crack_move>0&&s.crack_move-s.give_move<0.08f*p.w)) mark(s.give_move, s.give_load, "starts to give", 9);
	if(s.crack_move>0) for(const auto& q : s.steps) if(q.move==s.crack_move) { mark(q.move, q.load, s.layers ? "layers split" : "first crack", -24); break; }
	const int i = std::clamp((int)std::lround(app.pull_at), 1, (int)s.steps.size()-1);
	const ImVec2 at = p(s.steps[i].move, s.steps[i].load*N);
	d->AddLine({at.x, p.a.y}, {at.x, p.b.y}, IM_COL32(255, 210, 90, 120), 1.5f);
	d->AddCircleFilled(at, 5, IM_COL32(255, 210, 90, 255));
	const bool inside = mouse.x>=p.a.x-8&&mouse.x<=p.b.x+8&&mouse.y>=box.y&&mouse.y<=box.w&&!ImGui::GetIO().WantCaptureMouse;
	if(inside&&app.drag==App::NONE) {
		size_t near = 1;
		for(size_t k=1; k<s.steps.size(); k++) if(fabsf(p(s.steps[k].move, 0).x-mouse.x)<fabsf(p(s.steps[near].move, 0).x-mouse.x)) near = k;
		if(ImGui::IsMouseDown(0)) { app.pull_at = (float)near; app.follow = app.playing = false; }
		string tip = "Moved "+number(s.steps[near].move, 2)+" mm"+(springy_mount(app.pulled->part) ? " without the mount: " : ": ")+weight_text(s.steps[near].load*App::total(app.pulled->part), 3);
		if(app.pulled->part.forces.size()>1) tip += " in total";
		ImGui::SetTooltip("%s", tip.c_str());
	}
}

static void overlay(App& app, const Viewport& v) {
	ImDrawList* d = ImGui::GetBackgroundDrawList();
	const ImVec2 mouse = ImGui::GetIO().MousePos;
	const ImU32 text=IM_COL32(225, 232, 240, 255), dim=IM_COL32(150, 165, 185, 255), red=IM_COL32(255, 105, 95, 255);
	const Part& part = app.part;
	if(app.tab==App::TEST) pull_chart(app, v);
	d->PushClipRect({v.x, v.y}, {v.x+v.w, v.y+v.h});
	const Result* r = app.result();
	const bool fresh = app.fresh()&&r;

	if(app.show_axes) { // from the corner of the box around the model
		const Vec3 h=app.half(), o={-h.x, -h.y, -h.z};
		const float l = 0.16f*part.mm;
		for(int a=0; a<3; a++) {
			const Vec3 e = {a==0 ? l : 0, a==1 ? l : 0, a==2 ? l : 0};
			ImVec2 p, q;
			const Vec3 from = o-(0.05f*part.mm)*Vec3{1, 1, 1};
			if(on_screen(app, from, p)&&on_screen(app, from+e, q)) { d->AddLine(p, q, axis_colors[a], 2); d->AddText({q.x+4, q.y-8}, axis_colors[a], axis_names[a]); }
		}
	}
	if(show_places(app)&&app.drag==App::NONE) for(const auto& h : app.model->features.holes) {
		const Patch p = app.in_hole(h);
		ImVec2 q;
		if(app.taken(p)||!on_screen(app, app.moved(p.point), q)) continue;
		const bool over = hypotf(q.x-mouse.x, q.y-mouse.y)<12;
		const ImU32 c = over ? yellow : IM_COL32(120, 235, 190, 230);
		d->AddCircleFilled(q, over ? 11 : 9, IM_COL32(16, 21, 29, 220));
		d->AddCircle(q, over ? 11 : 9, c, 0, 2);
		d->AddLine({q.x-4, q.y}, {q.x+5, q.y}, c, 2);
		d->AddLine({q.x, q.y-4}, {q.x, q.y+5}, c, 2);
		if(over) ImGui::SetTooltip(app.tab==App::ANCHORS ? "Click to put a screw here (%s mm hole)" : "Click to put a force on this %s mm hole", number(2*h.radius*part.mm, 2).c_str());
	}
	for(int i=0; i<(int)part.anchors.size(); i++) {
		ImVec2 q;
		if(!on_screen(app, app.moved(part.anchors[i].point), q)) continue;
		const bool on = app.tab==App::ANCHORS&&i==app.anchor;
		const ImU32 c = on ? yellow : IM_COL32(120, 235, 190, 255);
		d->AddRectFilled({q.x-5, q.y-5}, {q.x+5, q.y+5}, c, 2); // a lock
		d->AddCircle({q.x, q.y-6}, 4, c, 0, 2);
		if(app.tab==App::ANCHORS) label(d, {q.x+12, q.y-9}, "Anchor "+std::to_string(i+1), c);
	}
	for(int i=0; i<(int)part.forces.size(); i++) {
		const Force& f = part.forces[i];
		Vec3 a, b;
		bool free_from;
		app.arrow(f, a, b, free_from);
		ImVec2 p, q;
		if(!on_screen(app, a, p)||!on_screen(app, b, q)) continue;
		const bool on = app.tab==App::FORCES&&i==app.force;
		const ImU32 c = on ? yellow : IM_COL32(120, 215, 255, 255);
		const float x=q.x-p.x, y=q.y-p.y, l=std::max(hypotf(x, y), 1e-3f), k=std::min(16.0f, 0.5f*l)/l;
		d->AddLine(p, {q.x-0.7f*k*x, q.y-0.7f*k*y}, IM_COL32(10, 14, 20, 160), 7);
		d->AddLine(p, {q.x-0.7f*k*x, q.y-0.7f*k*y}, c, on ? 4.0f : 3.0f);
		d->AddTriangleFilled(q, {q.x-k*(x+0.45f*y), q.y-k*(y-0.45f*x)}, {q.x-k*(x-0.45f*y), q.y-k*(y+0.45f*x)}, c);
		const ImVec2 end = free_from ? p : q;
		if(on) d->AddCircleFilled(end, 6, c);
		label(d, {end.x+12, end.y-8}, weight_text(f.newton, 3), c);
	}
	const StretchStep* const step = app.step();
	double breaking = 0; // how many times the forces
	const Result* const plain = fresh&&!step ? &app.shown->result : nullptr; // r can be the shape in which it folds
	const bool folds = plain&&plain->folds_first;
	if(plain) breaking = plain->limit()/app.scale();
	const bool single = part.forces.size()==1;
	auto load_text = [&](double times, int digits=2) { return single ? weight_text(times*part.forces[0].newton, digits) : number(times, digits)+" x these forces"; };
	if(step) {
		const WeakSpot& w = r->weak[0];
		ImVec2 q;
		if(on_screen(app, app.moved(w.p), q)) { d->AddCircle(q, 13, IM_COL32(10, 14, 20, 200), 0, 5); d->AddCircle(q, 13, IM_COL32(255, 255, 255, 255), 0, 2.5f); }
	} else if(fresh&&app.placing==App::NOTHING&&app.drag<App::SLIDE_ANCHOR) {
		std::vector<WeakSpot> spots = r->weak;
		if(folds) spots.assign(1, {plain->fold_at, 1, false}); // it never gets to where it would break
		for(int i=(int)spots.size()-1; i>=0; i--) {
			const WeakSpot& w = spots[i];
			ImVec2 q;
			if(!on_screen(app, app.moved(w.p), q)) continue;
			if((int)app.spot_hidden.size()>i&&app.spot_hidden[i]&&i) { // behind the part
				d->AddCircle(q, 9, IM_COL32(255, 255, 255, 60), 0, 1.5f);
				continue;
			}
			const ImU32 c = i ? IM_COL32(255, 235, 215, 255) : IM_COL32(255, 255, 255, 255);
			d->AddCircleFilled(q, i ? 9 : 13, IM_COL32(10, 14, 20, 110));
			d->AddCircle(q, i ? 9 : 13, IM_COL32(10, 14, 20, 200), 0, 5);
			d->AddCircle(q, i ? 9 : 13, c, 0, 2.5f);
			const string n = std::to_string(i+1);
			const ImVec2 z = ImGui::CalcTextSize(n.c_str());
			d->AddText({q.x-0.5f*z.x+1, q.y-0.5f*z.y+1}, IM_COL32(0, 0, 0, 255), n.c_str());
			d->AddText({q.x-0.5f*z.x, q.y-0.5f*z.y}, c, n.c_str());
			const float distance = hypotf(q.x-mouse.x, q.y-mouse.y);
			if(i==0) {
				const string s = (folds ? "Folds sideways here, at about " : app.fold_shape() ? "Would fold sideways here, at about " : "First damage here, at about ")+load_text(app.fold_shape() ? plain->folds/app.scale() : breaking);
				const float width = ImGui::CalcTextSize(s.c_str()).x;
				ImVec2 at = {q.x+24, q.y-38};
				if(at.x+width>v.x+v.w-14) at.x = q.x-24-width;
				d->AddLine({q.x+(at.x>q.x ? 9 : -9), q.y-9}, {at.x>q.x ? at.x-6 : at.x+width+6, at.y+9}, c, 1.5f);
				label(d, at, s, IM_COL32(255, 255, 255, 255), IM_COL32(150, 35, 30, 235));
			} else if(distance<12) ImGui::SetTooltip("Another weak spot.\nOn its own it would be damaged at about %s.", load_text(1/(w.usage*app.scale())).c_str());
		}
	}
	// ---- numbers
	{
		struct Row { string a, b; ImU32 c; };
		std::vector<Row> rows;
		string note;
		ImU32 note_color = dim;
		const bool old = !fresh&&!step&&app.old_result()&&app.complete()&&(!app.automatic||app.cancelled);
		string banner;
		if(part.anchors.empty()||part.forces.empty()) note = part.anchors.empty() ? "Add an anchor: where is the part held?" : "Add a force: what pulls or pushes on it?";
		else if(step) {
			const Stretch& s = app.pulled->stretch;
			auto load = [&](double times) { return part.forces.size()==1 ? weight_text(times*app.pulled->part.forces[0].newton) : weight_text(times*App::total(app.pulled->part))+" in total"; };
			rows.push_back({"Holds at most", app.pull_done ? load(s.peak_load) : "testing...", text});
			rows.push_back({"Starts to give at", s.give_load>0 ? load(s.give_load) : app.pull_done ? "nothing to see before" : "-", text});
			rows.push_back({"First crack", s.crack_move>0 ? "after "+number(s.crack_move, 2)+" mm, "+(!part.material.printed ? "in the metal" : s.layers ? "layers split" : "plastic tears") : app.pull_done ? "none, it folds instead" : "-", text});
			rows.push_back({"On screen", load(step->load)+", moved "+number(step->move, 2)+" mm", text});
			if(app.pull_done&&s.crack_move>0) note = s.give_load>0&&s.give_move<0.6f*s.crack_move ? "It bends a lot before it breaks: you will see it coming." : s.give_load>0 ? "It gives a little before it breaks." : "It snaps without warning.";
			if(s.folds>0&&s.peak_load>s.folds) {
				rows.push_back({"Folds sideways at", "about "+load(s.folds), red});
				note = "It folds sideways before it gets that far. This test doesn't see that.";
				note_color = yellow;
			}
			if(app.pull_done&&r->pockets) { const InfillAnswer a = infill_answer(*r, &s, nullptr, app.full_test(), 1, load); note += (note.empty() ? "" : "\n")+a.title+" "+a.text; }
			if(const Stretch* const f = app.pull_done&&s.peak_load>0 ? app.weak_test() : nullptr) {
				rows.insert(rows.begin()+1, {"If layers stick badly", load(f->peak_load), f->peak_load<0.8f*s.peak_load ? yellow : text});
				note += string(note.empty() ? "" : "\n")+(f->peak_load<0.9f*s.peak_load ? "It depends on how well the layers stick. Count on the lower number, or turn the part." : "How well the layers stick hardly matters here.");
			}
			if(const Stretch* const f = app.pull_done&&s.peak_load>0 ? app.full_test() : nullptr) {
				rows.insert(rows.begin()+1, {"100 % filled", load(f->peak_load)+", "+number(f->peak_load/s.peak_load, 2)+" x that", text});
				if(!r->pockets) note += string(note.empty() ? "" : "\n")+(f->peak_load<1.1f*s.peak_load ? "More infill brings almost nothing." : "More infill makes it stronger, up to this.");
			}
			if(r->bend>0.1f*part.mm) { note += string(note.empty() ? "" : "\n")+"It bends so far here that the numbers get rough."; note_color = yellow; }
		} else if(fresh) {
			const bool broken = breaking<=1;
			rows.push_back({folds ? "Folds sideways at" : "First damage at", "about "+load_text(breaking), broken ? red : text});
			string peak; // the weakest spot is one that isn't like that in reality
			if(!folds&&plain->peak!=PEAK_REAL) {
				if(plain->away.usage>0) rows.push_back({plain->peak==PEAK_CORNER ? "Away from the corner" : plain->peak==PEAK_ANCHOR ? "Away from the anchor" : plain->peak==PEAK_HOLE ? "Away from the hole" : "Away from the force", load_text(1/(plain->away.usage*app.scale())), text});
				peak = plain->peak==PEAK_CORNER ? "Sharp inner corner: a small rounding there makes it stronger." : plain->peak==PEAK_ANCHOR ? "The weakest spot is at the edge of an anchor, which hardly gives here. If the real mount is softer, it is less loaded: choose it at Anchors, Held by." : plain->peak==PEAK_HOLE ? "The weakest spot is right next to a held hole. In the program the screw also pulls at the wall of the hole, a real one only pushes. So this number is rough." : "The weakest spot is at the edge of the place where the force acts. How loaded it really is depends on what pushes there.";
				if(plain->coarse&&plain->peak==PEAK_CORNER) peak += " The blocks are coarser than a printed line, so this number is estimated.";
			}
			rows.push_back({"Load now", 1/breaking<2 ? number(100/breaking, 2)+" % of that" : number(1/breaking, 2)+" x that", broken ? red : text});
			if(folds) rows.push_back({"Would break at", load_text(plain->damage()/app.scale()), text});
			else if(part.material.printed) rows.push_back({"What gives way", plain->weak[0].layers ? "layers split apart" : "the plastic itself", text});
			else rows.push_back({"What gives way", "metal bends for good", text});
			rows.push_back({"Bends by", number(plain->bend*app.scale(), 2)+" mm", text});
			if(plain->give>0.02f*plain->bend) rows.push_back({"The mount gives", number(plain->give*app.scale(), 2)+" mm", text});
			rows.push_back({"Everyday limit (1/2)", load_text(breaking/2), text});
			const bool far = plain->bend*app.scale()>0.1f*part.mm;
			note = folds ? string("Too long and thin: it bows out before it breaks.")+(part.material.printed ? " Under load for months it folds much earlier." : "") : !r->warning.empty() ? r->warning : far ? "It bends so far that the numbers get very rough." : part.material.printed ? "It often holds more before it snaps: see Test." : "Rough estimates, for comparing";
			if(!peak.empty()) note = r->warning.empty()&&!far ? peak : note+"\n"+peak;
			if(folds||!r->warning.empty()||far||!peak.empty()) note_color = yellow;
			if(plain->pockets) {
				rows.push_back({"Infill", "real, "+number(plain->cells_per_line, 2)+" blocks/line", text});
				const InfillAnswer a = infill_answer(*plain, nullptr, nullptr, nullptr, 1/app.scale(), load_text);
				note = a.title+" "+a.text+(folds||far ? " "+note : peak.empty() ? "" : "\n"+peak);
			} else if(part.printed) rows.push_back({"Infill", "averaged", text});
		} else if(app.shown&&app.shown->model==app.model&&!app.shown->result.ok&&!app.worker.busy()) { note = app.shown->result.error; note_color = yellow; }
		else if(old) { // still there to compare, but nobody should take it for the new one
			const Part& p = app.shown->part;
			const double breaking = 1/r->weak[0].usage;
			auto load = [&](double times) { return p.forces.size()==1 ? weight_text(times*p.forces[0].newton) : number(times, 2)+" x the old forces"; };
			banner = app.worker.busy() ? "Calculating..." : app.cancelled ? "Cancelled - press Calculate" : "Settings changed - press Calculate";
			rows.push_back({"Before the change:", "", dim});
			rows.push_back({"First damage at", "about "+load(breaking), dim});
			rows.push_back({"Load", 1/breaking<2 ? number(100/breaking, 2)+" % of that" : number(1/breaking, 2)+" x that", dim});
			rows.push_back({"Bends by", number(r->bend, 2)+" mm", dim});
			if(app.tab!=App::MATERIAL) note = "The colors are the old ones, too.";
		} else note = app.worker.busy()||(app.automatic&&!app.cancelled) ? "Calculating..." : app.cancelled ? "Cancelled - press Calculate" : "Press Calculate to see the load.";
		const float line=20, left=165, w=350;
		const ImVec2 z = note.empty() ? ImVec2(0, 0) : ImGui::CalcTextSize(note.c_str(), nullptr, false, w-24);
		const ImVec2 o = {v.x+16, v.y+14};
		const float top = banner.empty() ? 0 : 26;
		d->AddRectFilled(o, {o.x+w, o.y+18+top+line*rows.size()+z.y}, IM_COL32(16, 21, 29, 215), 8);
		float y = o.y+9;
		if(!banner.empty()) { d->AddRect(o, {o.x+w, o.y+18+top+line*rows.size()+z.y}, yellow, 8, 0, 1.5f); d->AddText({o.x+12, y}, yellow, banner.c_str()); y += top; }
		for(const Row& q : rows) { d->AddText({o.x+12, y}, dim, q.a.c_str()); d->AddText({o.x+12+left, y}, q.c, q.b.c_str()); y += line; }
		d->AddText(nullptr, 0, {o.x+12, y}, note_color, note.c_str(), nullptr, w-24);
	}
	if(r&&app.automatic&&app.worker.busy()) label(d, {v.x+0.5f*v.w-45, v.y+20}, "Calculating...", yellow);
	if(r&&app.tab!=App::MATERIAL) { // color scale
		const float w=240, x=v.x+v.w-2*cube_radius-w-36, y=v.y+18;
		d->AddRectFilled({x-12, y-6}, {x+w+12, y+52}, IM_COL32(16, 21, 29, 200), 8);
		const float top = app.fold_shape() ? 1 : app.by_bending ? r->bend*app.scale() : app.to_breaking ? 1 : r->weak[0].usage*app.scale();
		d->AddText({x, y}, text, app.fold_shape() ? fresh ? "Folding (% of the most)" : "Old folding (% of the most)" : app.by_bending ? fresh ? "Bending (mm)" : "Old bending (mm)" : step ? "Stretch (% of breaking)" : fresh ? "Load (% of the strength)" : "Old load (% of the strength)");
		for(int i=0; i<60; i++) d->AddRectFilled({x+w*i/60, y+20}, {x+w*(i+1)/60+0.5f, y+29}, ramp((i+0.5f)/60));
		const double unit = app.by_bending&&!app.fold_shape() ? 1 : 100;
		for(int i=0; i<3; i++) {
			const string s = number(unit*top*i/2, 3);
			d->AddText({x+0.5f*w*i-0.5f*i*ImGui::CalcTextSize(s.c_str()).x, y+31}, dim, s.c_str());
		}
	}
	string help = app.placing==App::ANCHOR ? "Click the place where the part is held   |   Esc: cancel"
		: app.placing==App::BED ? "Click the side that was on the printer bed   |   Esc: cancel"
		: app.placing==App::FLOOR ? "Click the side that should be at the bottom   |   Esc: cancel"
		: app.placing==App::FORCE ? "Click the place where something pushes or pulls   |   Esc: cancel"
		: "Drag: look around   |   Wheel: zoom   |   Middle-drag: shift   |   Double-click: look at this spot";
	const float hw = ImGui::CalcTextSize(help.c_str()).x;
	label(d, {v.x+0.5f*(v.w-hw), v.y+v.h-34}, help, app.placing ? yellow : dim);
	if(!app.message.empty()&&seconds_since(app.message_time)<(app.message_is_error ? 12 : 7)) {
		const float w = ImGui::CalcTextSize(app.message.c_str()).x;
		label(d, {v.x+std::max(14.0f, 0.5f*(v.w-w)), v.y+v.h-68}, app.message, app.message_is_error ? IM_COL32(255, 150, 140, 255) : text);
	}
	if(app.placing) d->AddCircle(mouse, 14, yellow, 0, 2);
	view_cube(app, v, true);
	d->PopClipRect();
}

static void mouse(App& app, const Viewport& v, bool blocked) { // blocked: something else is under the mouse
	ImGuiIO& io = ImGui::GetIO();
	Camera& camera = app.camera;
	Part& part = app.part;
	const ImVec2 m = io.MousePos;
	const bool inside = !blocked&&!io.WantCaptureMouse&&m.x>=v.x;
	if(inside&&io.MouseWheel!=0) camera.zoom = std::clamp(camera.zoom*powf(1.15f, io.MouseWheel), 0.2f, 50.0f);
	if(app.placing&&ImGui::IsKeyPressed(ImGuiKey_Escape, false)) app.placing = App::NOTHING;
	const bool click = inside&&app.drag==App::NONE&&ImGui::IsMouseClicked(0);
	Vec3 point, normal;
	uint32_t triangle;
	if(click&&show_places(app)) for(const auto& h : app.model->features.holes) { // the + on a free hole
		const Patch p = app.in_hole(h);
		ImVec2 q;
		if(app.taken(p)||!on_screen(app, app.moved(p.point), q)||hypotf(q.x-m.x, q.y-m.y)>=12) continue;
		if(app.tab==App::ANCHORS) app.add_anchor(p);
		else app.add_force(p);
		app.placing = App::NOTHING;
		return;
	}
	if(click&&app.placing) {
		if(!app.pick(m.x, m.y, point, normal, triangle)) { app.drag = App::ORBIT; return; } // turning the view is still possible
		if(app.placing==App::BED) { app.set_layers(-1.0f*normal); app.placing = App::NOTHING; return; }
		if(app.placing==App::FLOOR) { app.placing = App::NOTHING; app.turn_by(rotation_between(normal, {0, 0, -1})); return; }
		const Patch p = app.place_at(point, normal, triangle, app.placing==App::ANCHOR);
		if(app.placing==App::ANCHOR) { app.add_anchor(p); if(part.forces.empty()) app.say("Next: press \"Add force\" under Forces."); }
		else app.add_force(p);
		app.placing = App::NOTHING;
		return;
	}
	if(click) {
		for(int i=0; i<(int)part.forces.size()&&app.drag==App::NONE; i++) {
			Vec3 a, b;
			bool free_from;
			app.arrow(part.forces[i], a, b, free_from);
			ImVec2 p, q;
			if(!on_screen(app, a, p)||!on_screen(app, b, q)) continue;
			const ImVec2 end=free_from ? p : q, foot=free_from ? q : p;
			if(hypotf(end.x-m.x, end.y-m.y)<13) app.drag = App::TURN_FORCE;
			else if(distance_to_line(m, foot, end)<8) app.drag = App::SLIDE_FORCE;
			if(app.drag!=App::NONE) { app.force = i; app.show_tab = App::FORCES; }
		}
		for(int i=0; i<(int)part.anchors.size()&&app.drag==App::NONE; i++) {
			ImVec2 q;
			if(on_screen(app, app.moved(part.anchors[i].point), q)&&hypotf(q.x-m.x, q.y-m.y)<12) { app.anchor = i; app.show_tab = App::ANCHORS; app.drag = App::SLIDE_ANCHOR; }
		}
	}
	const bool dragged = hypotf(m.x-io.MouseClickedPos[0].x, m.y-io.MouseClickedPos[0].y)>4;
	if(dragged&&app.drag==App::SLIDE_FORCE&&app.force<(int)part.forces.size()&&app.pick(m.x, m.y, point, normal, triangle)) {
		Force& f = part.forces[app.force];
		const Patch p = app.place_at(point, normal, triangle, false);
		const float r = f.place.radius;
		const Patch::Kind kind = f.place.kind;
		f.place = p;
		f.place.radius = r;
		if(kind==Patch::FACE&&p.kind==Patch::SPOT) f.place.kind = Patch::FACE;
	}
	if(dragged&&app.drag==App::SLIDE_ANCHOR&&app.anchor<(int)part.anchors.size()&&app.pick(m.x, m.y, point, normal, triangle)) {
		Patch& a = part.anchors[app.anchor];
		const bool spot = a.kind==Patch::SPOT;
		const float r = a.radius;
		a = app.place_at(point, normal, triangle, !spot);
		a.radius = r;
	}
	if(dragged&&app.drag==App::TURN_FORCE&&app.force<(int)part.forces.size()) { // keep the end of the arrow under the mouse, parallel to the screen
		Force& f = part.forces[app.force];
		Vec3 right, up, toward, o, d, a, b;
		bool free_from;
		camera.axes(right, up, toward);
		camera.ray(m.x, m.y, o, d);
		app.arrow(f, a, b, free_from);
		const Vec3 foot=free_from ? b : a, end=free_from ? a : b;
		const float k = dot(d, toward);
		if(fabsf(k)>1e-3f) {
			const Vec3 target = o+(dot(end-o, toward)/k)*d;
			Vec3 n = free_from ? foot-target : target-foot;
			if(length(n)>0.02f*part.mm) {
				n = (1/length(n))*n;
				if(!io.KeyCtrl) for(int axis=0; axis<3; axis++) for(float sign : {-1.0f, 1.0f}) { // snap to the axes
					const Vec3 e = {axis==0 ? sign : 0, axis==1 ? sign : 0, axis==2 ? sign : 0};
					if(dot(n, e)>0.985f) n = e;
				}
				f.aim(n);
			}
		}
	}
	if(inside&&ImGui::IsMouseDoubleClicked(0)&&app.drag==App::NONE&&app.pick(m.x, m.y, point, normal, triangle)) {
		camera.focus = point;
		camera.zoom = std::min(2*camera.zoom, 50.0f);
		return;
	}
	if(inside&&app.drag==App::NONE) {
		if(ImGui::IsMouseClicked(0)||ImGui::IsMouseClicked(1)) app.drag = App::ORBIT;
		else if(ImGui::IsMouseClicked(2)) app.drag = App::PAN;
	}
	if(app.drag==App::ORBIT) camera.orbit(io.MouseDelta.x, io.MouseDelta.y);
	if(app.drag==App::PAN) camera.pan(io.MouseDelta.x, io.MouseDelta.y);
	if(!ImGui::IsMouseDown(0)&&!ImGui::IsMouseDown(1)&&!ImGui::IsMouseDown(2)) app.drag = App::NONE;
	if(!io.WantTextInput&&ImGui::IsKeyPressed(ImGuiKey_Delete, false)) {
		if(app.tab==App::ANCHORS&&app.anchor<(int)part.anchors.size()) part.anchors.erase(part.anchors.begin()+app.anchor);
		if(app.tab==App::FORCES&&app.force<(int)part.forces.size()) part.forces.erase(part.forces.begin()+app.force);
	}
}

static bool save_window(const string& path, int w, int h) {
	std::vector<unsigned char> a((size_t)w*h*3), b(a.size());
	glPixelStorei(GL_PACK_ALIGNMENT, 1);
	glReadPixels(0, 0, w, h, GL_RGB, GL_UNSIGNED_BYTE, a.data());
	for(int y=0; y<h; y++) memcpy(&b[(size_t)y*w*3], &a[(size_t)(h-1-y)*w*3], (size_t)w*3);
	return lodepng::encode(path, b, (unsigned)w, (unsigned)h, LCT_RGB)==0;
}

// --test-ui: drives the real window code without a visible window and saves pictures
struct Script {
	string prefix; // empty: off
	int part = 0;  // 0: everything, 1: the break test, 3: turning, 4: only the file, 5: the Calculate button, 2: the rest
	size_t step = 0;
	int wait = 0;
	bool failed = false;
	struct Step { const char* name; std::function<void()> act; std::function<bool()> check; };
	std::vector<Step> steps;
};
static void make_script(Script& s, App& app, const string& file) {
	auto to = [&app](Vec3 p) { ImVec2 q; on_screen(app, app.moved(p), q); ImGui::GetIO().AddMousePosEvent(q.x, q.y); return q; };
	auto button = [](bool down) { ImGui::GetIO().AddMouseButtonEvent(0, down); };
	auto ready = [&app] { return app.fresh()&&app.result(); };
	auto press = [&app](const char* name) { const bool calculate = !strcmp(name, "Calculate"); ImGui::GetIO().AddMousePosEvent(calculate ? 180.0f : 315.0f, ImGui::GetIO().DisplaySize.y-footer_height+4+52); }; // in the footer
	auto old = std::make_shared<Part>();
	s.steps = {
		{"bracket", [] {}, ready},
		{"forces", [&app] { app.show_tab = App::FORCES; }, ready},
		{"material", [&app] { app.show_tab = App::MATERIAL; app.set_layers({0, 1, 0}); }, ready},
		{"mount", [&app] { app.show_tab = App::ANCHORS; for(Patch& a : app.part.anchors) a.mount = 2; }, [&app, ready] { return ready()&&app.result()->give>0; }},
		{"cut", [&app] { for(Patch& a : app.part.anchors) a.mount = 0; app.show_tab = App::VIEW; app.cut = true; app.cut_axis = 1; app.cut_at = 0; app.camera.look_from({0.3f, 1, 0.4f}); }, ready},
		{"cells", [&app] { app.cut = false; app.cells = true; app.to_breaking = true; }, ready},
		{"", [&app, old] { app.cells = app.to_breaking = false; app.part.anchors.clear(); app.show_tab = App::ANCHORS; app.camera.reset(); app.exaggerate = 0; *old = app.part; }, [&app] { return app.part.anchors.empty(); }},
		{"", [&app, to] { to(app.part.mm*app.model->features.holes[0].center); }, nullptr}, // click the + on a hole
		{"plus", [button] { button(true); }, [&app] { return app.part.anchors.size()==1&&app.part.anchors[0].kind==Patch::HOLE; }},
		{"", [&app, button] { button(false); app.placing = App::ANCHOR; }, nullptr},
		{"", [&app, to] { to({0, 15, -app.half().z+6}); }, nullptr}, // click the top of the arm
		{"", [button] { button(true); }, [&app] { return app.part.anchors.size()==2&&app.part.anchors[1].kind==Patch::FACE&&app.placing==App::NOTHING; }},
		{"", [&app, button] { button(false); app.part.anchors.pop_back(); app.show_tab = App::FORCES; }, nullptr},
		{"", [&app, to] { Vec3 a, b; bool f; app.arrow(app.part.forces[0], a, b, f); to(f ? a : b); }, nullptr}, // drag the end of the arrow
		{"", [button] { button(true); }, [&app] { return app.drag==App::TURN_FORCE; }},
		{"", [] { const ImVec2 p = ImGui::GetIO().MousePos; ImGui::GetIO().AddMousePosEvent(p.x-90, p.y+20); }, nullptr},
		{"turned", [button] { button(false); }, [&app, ready] { return app.part.forces[0].tilt>-85&&ready(); }},
		{"", [&app] { app.part.forces[0].newton *= 100; }, [&app, ready] { return ready()&&app.shown->result.weak[0].usage*app.scale()>1; }},
		{"too-much", [&app] { app.exaggerate = 1; }, ready},
		{"", [&app, old] { app.save("test setup"); *old = app.part; app.load_shape(SHAPE_HOOK); }, [&app, ready] { return ready()&&app.part.anchors.size()==1; }},
		{"hook", [&app] { app.show_tab = App::MODEL; }, ready},
		{"", [&app] { app.open_setup(app.setup_path("test setup")); }, [&app, old, ready] { float k; return scaled(*old, app.part, k)&&fabsf(k-1)<1e-5f&&ready(); }},
		{"beam", [&app] { app.load_shape(SHAPE_BEAM); app.show_tab = App::VIEW; app.by_bending = true; }, ready},
		{"plate", [&app] { app.load_shape(SHAPE_PLATE); app.by_bending = false; app.part.infill = 0.2f; }, ready},
		{"two-forces", [&app] { app.load_shape(SHAPE_BRACKET); app.part.infill = 1; Force f = app.part.forces[0]; f.place.point.y += 18; f.newton = 49; app.part.forces.push_back(f); app.show_tab = App::FORCES; }, ready},
		{"", [&app] { app.load_shape(SHAPE_HOOK); app.show_tab = App::TEST; }, ready},
		{"test-pla", [&app] { app.start_pull(); }, [&app] { return app.pull_fresh()&&app.pull_done; }},
		{"", [&app] { app.set_layers({1, 0, 0}); }, ready},
		{"", [&app] { app.start_pull(); }, [&app] { return app.pull_fresh()&&app.pull_done; }},
		{"", [&app] { app.set_layers({0, 0, 1}); for(int i=0; i<material_count; i++) if(!strcmp(materials[i].name, "PETG")) app.part.material = materials[i]; }, ready},
		{"test-compare", [&app] { app.start_pull(); }, [&app] { return app.pull_fresh()&&app.pull_done&&app.curves.size()==2; }},
		{"test-earlier", [&app] { app.pull_at = 4; }, [&app] { return app.step()!=nullptr; }},
		{"material-curve", [&app] { app.show_tab = App::MATERIAL; }, ready},
		{"folds", [&app] {
			app.load_shape(SHAPE_BEAM);
			const Vec3 h = app.half();
			TriMesh m = app.model->mesh;
			for(Vec3& p : m.v) p = {p.x*2*h.x*2, p.y*2*h.x*0.5f, p.z*2*h.x*0.5f}; // 200 x 5 x 5 mm
			m.normalize();
			app.set_mesh(std::move(m), 200);
			Patch a;
			a.kind = Patch::FACE;
			a.point = {-100, 0, 0};
			a.normal = {-1, 0, 0};
			app.part.anchors = {a};
			a.point = {100, 0, 0};
			a.normal = {1, 0, 0};
			app.add_force(a);
			app.part.forces.back().aim({-1, 0, 0});
			app.part.forces.back().newton = 5;
			app.show_tab = App::VIEW;
		}, ready},
		{"folding-shape", [&app] { app.by_folding = true; app.camera.look_from({0, -0.3f, 1}); }, ready},
		{"folds-test", [&app] { app.by_folding = false; app.show_tab = App::TEST; app.start_pull(); }, [&app] { return app.pulled&&app.pulled->stretch.steps.size()>9; }},
		{"", [&app] { app.worker.cancel(); app.pull_done = true; }, nullptr},
		{"tilted", [&app] { app.load_shape(SHAPE_BRACKET); for(int i=0; i<material_count; i++) if(!strcmp(materials[i].name, "PLA")) app.part.material = materials[i]; app.show_tab = App::MATERIAL; app.set_layers({0.5f, 0, 0.866f}); }, ready},
		{"model-turned", [&app] { app.show_tab = App::MODEL; app.turn_model({30, 20, 45}); }, ready},
		{"turned-cut", [&app] { app.show_tab = App::VIEW; app.cut = true; app.cut_axis = 1; app.cut_at = 0; }, ready},
		{"", [&app, old] { app.cut = false; app.save("turned"); *old = app.part; app.load_shape(SHAPE_HOOK); }, ready},
		{"", [&app] { app.open_setup(app.setup_path("turned")); }, [&app, old, ready] { float k; return scaled(*old, app.part, k)&&app.model->angles.x==30&&ready(); }},
		{"", [&app, button] { app.show_tab = App::MODEL; app.turn_model({}); }, [&app] { return app.model->angles.x==0; }},
		{"", [&app] { app.placing = App::FLOOR; }, [&app] { return app.placing==App::FLOOR; }},
		{"", [&app, to] { to({-app.half().x+5, 0, app.half().z-2}); }, nullptr}, // click the front of the wall plate
		{"laid-down", [button] { button(true); }, [&app, ready] { return app.placing==App::NOTHING&&app.model->file&&app.model->mesh.half.z<app.model->file->mesh.half.x*1.01f&&ready(); }},
		{"", [&app, button] { button(false); app.load_shape(SHAPE_BRACKET); app.show_tab = App::MATERIAL; }, ready},
		{"manual-changed", [&app] { app.set_automatic(false); app.part.infill = 0.3f; app.set_layers({1, 0, 0}); }, [&app] { return !app.automatic&&!app.fresh()&&app.old_result()&&app.worker.idle()&&app.result(); }},
		{"", [&app] { app.show_tab = App::VIEW; app.part.anchors.pop_back(); app.part.forces[0].newton *= 3; }, [&app] { return app.worker.idle()&&app.old_result(); }},
		{"", [press] { press("Calculate"); }, nullptr},
		{"", [button] { button(true); }, nullptr},
		{"manual-working", [button] { button(false); ImGui::GetIO().AddMousePosEvent(1100, 860); }, [&app] { const Worker::Status s = app.worker.status(); return s.active&&s.stage==SOLVING&&s.share>0.3f; }},
		{"manual-done", [] {}, [&app, ready] { return ready()&&app.current()&&app.worker.idle(); }},
		{"", [&app] { app.part.forces[0].newton *= 2; }, [&app, ready] { return ready()&&app.worker.idle()&&app.scale()>1.9f; }}, // only scaling
		{"", [&app] { app.part.infill = 0.5f; ImGui::GetIO().AddKeyEvent(ImGuiKey_F5, true); }, [&app] { return app.worker.busy(); }},
		{"", [press] { ImGui::GetIO().AddKeyEvent(ImGuiKey_F5, false); press("Cancel"); }, nullptr},
		{"", [button] { button(true); }, nullptr},
		{"cancelled", [button] { button(false); ImGui::GetIO().AddMousePosEvent(1100, 860); }, [&app] { return app.cancelled&&!app.fresh()&&!app.worker.status().active; }},
		{"", [&app] { app.calculate(); }, ready},
		{"", [&app] { app.save("other setup"); app.open_setup(app.setup_path("other setup")); }, [&app] { return !app.automatic&&!app.fresh()&&app.worker.idle()&&!load_settings(app.settings_path).automatic; }},
		{"manual-test", [&app] { app.show_tab = App::TEST; app.start_pull(); }, [&app] { return app.pull_fresh()&&app.pulled->stretch.steps.size()>6; }}, // without Calculate
		{"manual-test-old", [&app] { app.part.infill = 0.8f; }, [&app] { return app.worker.pulling()&&app.pull_old(); }}, // goes on
		{"", [&app] { app.cancel(); }, [&app] { return app.pull_done&&app.worker.idle(); }},
		{"", [&app] { app.set_automatic(true); }, ready},
		{"", [&app] { app.part.infill = 0.6f; }, [&app] { const Worker::Status s = app.worker.status(); return s.active&&s.stage==SOLVING; }},
		{"", [&app] { app.part.infill = 0.7f; }, [&app] { return !app.worker.busy()||app.asked.infill==0.7f; }}, // the change stops it
		{"", [] {}, [&app, ready] { return ready()&&app.shown->part.infill==0.7f; }},
		{"", [&app] { app.part.infill = 0.6f; }, [&app] { return app.worker.busy(); }},
		{"", [&app] { app.cancel(); }, [&app] { return seconds_since(app.changed_time)>1.5f&&app.cancelled&&app.worker.idle()&&!app.fresh()&&app.shown->part.infill==0.7f; }}, // and it doesn't start again
		{"", [&app] { app.part.infill = 0.65f; }, ready}, // until the next change
		{"push", [&app, button] { button(false); app.load_shape(SHAPE_PLATE); app.show_tab = App::FORCES; app.part.forces[0].aim(-1.0f*app.part.forces[0].direction()); }, ready},
		{"smaller", [&app] { app.resize(40); app.show_tab = App::MODEL; }, ready},
	};
	auto find = [&](const char* name) { for(size_t i=0; i<s.steps.size(); i++) if(!strcmp(s.steps[i].name, name)) return i; return s.steps.size(); };
	const size_t a=find("test-pla")-1, b=find("folds"), e=find("manual-changed")-1, c=find("push"); // parts that can run on their own
	if(s.part==1) s.steps = {s.steps.begin()+a, s.steps.begin()+b};
	else if(s.part==3) s.steps = {s.steps.begin()+b, s.steps.begin()+e};
	else if(s.part==5) s.steps = {s.steps.begin()+e, s.steps.begin()+c};
	else if(s.part==4) s.steps.clear();
	else if(s.part==2) s.steps.erase(s.steps.begin()+a, s.steps.begin()+c);
	if(!file.empty()&&s.part!=1&&s.part!=3&&s.part!=5) s.steps.push_back({"file", [&app, file] { app.open(file); }, [&app, file] { return app.model_path==file; }});
	if(is_gcode(file)&&s.part!=1&&s.part!=3&&s.part!=5) { // held at its first hole or bottom, loaded at the far end
		s.steps.push_back({"gcode", [&app] {
			const Vec3 h = app.half();
			for(const auto& q : app.model->features.holes) if(app.part.anchors.size()<2) app.part.anchors.push_back(app.in_hole(q));
			Patch p;
			p.point = {-h.x, 0, 0};
			p.normal = {-1, 0, 0};
			p.kind = Patch::FACE;
			if(app.part.anchors.empty()) app.part.anchors.push_back(p);
			p.kind = Patch::SPOT;
			p.point = {h.x-8, 0, h.z};
			p.normal = {0, 0, 1};
			p.radius = 4;
			Vec3 o={h.x-8, 0, 2*h.z};
			float t;
			uint32_t k;
			if(hit(app.model->mesh, (1/app.part.mm)*o, {0, 0, -1}, t, k)) p.point.z = o.z-t*app.part.mm;
			app.add_force(p);
			app.part.forces.back().newton = 20;
			app.show_tab = App::MATERIAL;
		}, ready});
		s.steps.push_back({"gcode-lines", [&app] { app.show_tab = App::VIEW; app.lines = true; }, ready});
		s.steps.push_back({"gcode-infill", [&app] { app.lines_top = 0.5f; }, ready});
		s.steps.push_back({"gcode-test", [&app] { app.lines = false; app.show_tab = App::TEST; app.start_pull(); }, [&app] { return app.pull_done&&app.can_compare(); }});
		s.steps.push_back({"gcode-compare", [&app] { app.start_compare(); }, [&app] { return !app.comparing&&app.full_test()&&app.curves.size()==1; }});
		s.steps.push_back({"gcode-weak", [&app] { app.start_weaken(); }, [&app] { return !app.comparing&&app.weak_test()&&app.curves.size()==2; }});
		s.steps.push_back({"gcode-turned", [&app] { app.turn_model({0, 90, 20}); app.lines = true; app.lines_top = 0.7f; app.show_tab = App::VIEW; }, ready});
	}
}

static int run_window(App& app, const string& file, Script& script) {
	const bool scripted = !script.prefix.empty();
	glfwSetErrorCallback([](int, const char* text) { fprintf(stderr, "Window system: %s\n", text); });
	if(!glfwInit()) { fprintf(stderr, "Can't open a window.\n"); return 1; }
	glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
	glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
	glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
	glfwWindowHint(GLFW_SAMPLES, 4);
	if(scripted) glfwWindowHint(GLFW_VISIBLE, GLFW_FALSE);
	GLFWwindow* window = glfwCreateWindow(1500, 900, "Strength Test", nullptr, nullptr);
	if(!window) { glfwTerminate(); return 1; }
	glfwMakeContextCurrent(window);
	glfwSwapInterval(scripted ? 0 : 1);
	glfwSetWindowUserPointer(window, &app);
	glfwSetDropCallback(window, [](GLFWwindow* w, int n, const char** paths) {
		if(n>0) ((App*)glfwGetWindowUserPointer(w))->open(paths[0]);
	});
	IMGUI_CHECKVERSION();
	ImGui::CreateContext();
	ImGuiIO& io = ImGui::GetIO();
	io.IniFilename = nullptr;
	io.ConfigDragClickToInputText = true;
	for(const char* font : {"/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", "/usr/share/fonts/TTF/DejaVuSans.ttf", "/usr/share/fonts/dejavu-sans-fonts/DejaVuSans.ttf"}) {
		if(FILE* f = fopen(font, "rb")) { fclose(f); io.Fonts->AddFontFromFileTTF(font, 15); break; }
	}
	style();
	ImGui_ImplGlfw_InitForOpenGL(window, !scripted);
	ImGui_ImplOpenGL3_Init("#version 330");
	try { app.renderer.init(); }
	catch(const std::exception& e) { fprintf(stderr, "%s\n", e.what()); return 1; }
	app.renderer_ready = true;
	app.load_shape(SHAPE_BRACKET);
	if(scripted) make_script(script, app, file);
	else if(!file.empty()) app.open(file);
	Clock::time_point step_time = Clock::now();
	const Result* drawn = nullptr; // what the renderer has
	std::shared_ptr<Model> layers_of;
	Vec3 layers_dir;
	float layers_from = 0;

	while(!glfwWindowShouldClose(window)) {
		glfwPollEvents();
		{
			std::lock_guard<std::mutex> lock(app.dialog_mutex);
			if(app.dialog_result=="?") app.say("Install \"zenity\" for the file dialog, or drop a file on the window.", true);
			else if(!app.dialog_result.empty()) app.open(app.dialog_result);
			app.dialog_result.clear();
		}
		ImGui_ImplOpenGL3_NewFrame();
		ImGui_ImplGlfw_NewFrame();
		string shot;
		if(scripted) { // act, wait a few frames, check, next
			if(script.wait==0) { script.steps[script.step].act(); step_time = Clock::now(); }
			script.wait++;
		}
		ImGui::NewFrame();
		const float W=io.DisplaySize.x, H=io.DisplaySize.y, side=370;
		const Viewport v = { side, 0, std::max(W-side, 1.0f), std::max(H-(chart_on(app) ? chart_height : 0), 1.0f) };
		app.camera.view = v;
		panel(app, side, H);
		app.camera.animate(io.DeltaTime);
		{
			const ImVec4 box = chart_box(app, v); // the graph is no place to turn the model
			const ImVec2 at = io.MousePos;
			const bool on_chart = at.x>=box.x&&at.x<box.z&&at.y>=box.y&&at.y<box.w&&app.drag==App::NONE;
			const bool on_cube = view_cube(app, v, false);
			if(!on_chart) mouse(app, v, on_cube);
		}
		if(app.playing&&app.pull_fresh()) {
			app.pull_at += 5*io.DeltaTime;
			const float last = (float)app.pulled->stretch.steps.size()-1;
			if(app.pull_at>=last) { app.pull_at = last; app.playing = false; }
		}
		if(io.KeyCtrl&&ImGui::IsKeyPressed(ImGuiKey_S, false)) {
			if(app.setup_name.empty()) app.want_save = true;
			else app.save(app.setup_name);
		}
		if(ImGui::IsKeyPressed(ImGuiKey_F5, false)&&!app.current()&&!app.worker.status().active) app.calculate();
		app.update(app.drag>=App::SLIDE_ANCHOR||(io.WantCaptureMouse&&ImGui::IsMouseDown(0)));
		app.update_covers();
		app.autosave();
		const Result* r = app.result();
		if(app.redraw||r!=drawn) { app.renderer.set_result(r); drawn = r; app.redraw = false; }
		if(r&&!app.step()&&app.model->mesh.triangles()<300000) { // which weak spots are behind the part?
			app.spot_hidden.assign(r->weak.size(), false);
			const Vec3 eye = app.camera.eye();
			for(size_t i=1; i<r->weak.size(); i++) {
				const Vec3 to = r->weak[i].p-eye;
				float t;
				uint32_t triangle;
				const float l = length(to);
				app.spot_hidden[i] = hit(app.model->mesh, (1/app.part.mm)*eye, (1/l)*to, t, triangle)&&t*app.part.mm<l-0.03f*app.part.mm;
			}
		}
		float wanted = 0; // the largest bend is drawn as 7 % of the model, but never smaller than it is
		if(r&&r->bend>0&&!app.undeformed()) wanted = app.fold_shape() ? app.exaggerate : app.exaggerate*std::max(0.07f*app.part.mm/(r->bend*app.scale()), std::min(1.0f, 0.3f*app.part.mm/(r->bend*app.scale())));
		if(app.step()) { // the same for the whole test, so that it can be seen growing
			float most = 1e-9f;
			for(const auto& s : app.pulled->stretch.steps) if(s.state) most = std::max(most, s.state->bend);
			app.shown_bend = wanted = app.exaggerate*std::max(1.0f, 0.10f*app.part.mm/most);
		}
		app.shown_bend += (wanted-app.shown_bend)*(1-expf(-14*std::min(io.DeltaTime, 0.1f)));
		if(fabsf(app.shown_bend-wanted)<0.004f*(wanted+1e-6f)||scripted) app.shown_bend = wanted;
		overlay(app, v);
		ImGui::Render();
		int fw, fh;
		glfwGetFramebufferSize(window, &fw, &fh);
		glViewport(0, 0, fw, fh);
		glClearColor(0.047f, 0.067f, 0.094f, 1);
		glClear(GL_COLOR_BUFFER_BIT|GL_DEPTH_BUFFER_BIT);
		Look look;
		look.result = r&&app.tab!=App::MATERIAL;
		look.scale = app.scale();
		look.by_bending = app.by_bending&&!app.fold_shape();
		if(app.fold_shape()) { look.scale = 1; look.top = 1; }
		else if(r) look.top = app.by_bending ? r->bend*app.scale() : app.to_breaking ? 1 : r->weak[0].usage*app.scale();
		look.exaggerate = app.shown_bend;
		if(app.cut) { look.slice_axis = app.cut_axis; const Vec3 h = app.half(); look.slice = 2*app.cut_at*(app.cut_axis==0 ? h.x : app.cut_axis==1 ? h.y : h.z); }
		look.cells = app.cells;
		look.lines = app.lines;
		look.lines_top = app.lines_top>=1 ? 1e30f : (2*app.lines_top-1)*app.model->straight().mesh.half.z*app.model->straight().mesh.source_size*app.part.mm/app.model->mesh.source_size;
		look.cracks = app.step()!=nullptr;
		if(app.show_layers&&app.part.material.printed) {
			look.layers = true;
			look.layer = app.part.layer;
			look.layer_direction = app.layers_shown();
			if(layers_of!=app.model||!same(layers_dir, look.layer_direction)) { // where the print starts
				layers_of = app.model;
				layers_dir = look.layer_direction;
				layers_from = 1e30f;
				for(const Vec3& p : app.model->mesh.v) layers_from = std::min(layers_from, dot(p, layers_dir));
			}
			look.layer_start = layers_from*app.part.mm;
		}
		std::vector<Colored> marks;
		for(size_t i=0; i<app.covers.size(); i++) {
			const bool anchor = i<app.part.anchors.size();
			const bool on = anchor ? app.tab==App::ANCHORS&&(int)i==app.anchor : app.tab==App::FORCES&&(int)(i-app.part.anchors.size())==app.force;
			const Patch& p = app.covers_of[i];
			const float round = p.kind==Patch::SPOT ? p.radius : 0;
			if(on) marks.push_back({app.covers[i], 1, 0.82f, 0.35f, p.point, round});
			else if(anchor) marks.push_back({app.covers[i], 0.35f, 0.80f, 0.62f, p.point, round});
			else marks.push_back({app.covers[i], 0.47f, 0.84f, 1, p.point, round});
		}
		app.renderer.draw(app.camera, look, marks, fw, fh, fw/std::max(W, 1.0f));
		glViewport(0, 0, fw, fh);
		ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
		if(app.want_shot) {
			app.want_shot = false;
			std::error_code ec; // "pictures" folder next to the program
			const std::filesystem::path dir = std::filesystem::read_symlink("/proc/self/exe", ec).parent_path()/"pictures";
			std::filesystem::create_directories(dir, ec);
			char stamp[64];
			const time_t now = time(nullptr);
			strftime(stamp, sizeof(stamp), "%Y-%m-%d_%H-%M-%S.png", localtime(&now));
			const string path = (dir/stamp).string();
			if(save_window(path, fw, fh)) app.say("Saved "+path);
			else app.say("Can't save "+path, true);
		}
		if(scripted&&script.wait>=4) {
			const Script::Step& s = script.steps[script.step];
			const bool good = !s.check||s.check(), late = seconds_since(step_time)>120;
			if((good&&(!*s.name||script.wait>=12))||late) {
				if(!good) { printf("  FAILED  step %zu %s: %s\n", script.step, s.name, app.shown ? app.shown->result.error.c_str() : ""); script.failed = true; }
				if(*s.name) { save_window(script.prefix+s.name+".png", fw, fh); printf("  %s\n", s.name); fflush(stdout); }
				script.wait = 0;
				if(++script.step==script.steps.size()) glfwSetWindowShouldClose(window, 1);
			}
		}
		glfwSwapBuffers(window);
	}
	if(!scripted&&!app.autosaved.empty()) { app.autosave_time = {}; app.autosave(); }
	app.renderer.close();
	ImGui_ImplOpenGL3_Shutdown();
	ImGui_ImplGlfw_Shutdown();
	ImGui::DestroyContext();
	glfwDestroyWindow(window);
	glfwTerminate();
	return script.failed ? 1 : 0;
}

int main(int argc, char** argv) {
	string file;
	Script script;
	for(int i=1; i<argc; i++) {
		const string a = argv[i];
		if(a=="--test") return run_tests(i+1<argc ? argv[i+1] : "");
		if(a=="--test-ui"&&i+1<argc) script.prefix = argv[++i];
		else if(a=="--part"&&i+1<argc) script.part = atoi(argv[++i]);
		else if(a=="--help"||a=="-h") { printf("Usage: strength-test [model.stl|.obj|.glb|.gltf|.gcode|.gcode.3mf|setup.strength]\n       strength-test --test [name]\n       strength-test --test-ui PREFIX [--part 1|2|3|4|5] [model]   saves pictures of every step\n"); return 0; }
		else file = a;
	}
	if(!script.prefix.empty()&&script.part==4&&file.empty()) { fprintf(stderr, "Part 4 plays through your own file: add a model or G-code at the end.\n"); return 1; }
	App app;
	std::error_code ec;
	app.setup_dir = !script.prefix.empty() ? script.prefix+"setups" : (std::filesystem::read_symlink("/proc/self/exe", ec).parent_path()/"setups").string();
	app.settings_path = !script.prefix.empty() ? script.prefix+"settings.txt" : (std::filesystem::read_symlink("/proc/self/exe", ec).parent_path()/"settings.txt").string();
	app.automatic = load_settings(app.settings_path).automatic;
	return run_window(app, file, script);
}
