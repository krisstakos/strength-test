#include "verdict.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>

InfillAnswer infill_answer(const Result& r, const Stretch* test, const Result* full, const Stretch* full_test, double forces, const std::function<std::string(double)>& load) {
	InfillAnswer a;
	if(!r.ok||!r.pockets) return a;
	const bool tested = test&&test->error.empty()&&!test->tears.empty();
	Place first = PLACE_WALL;
	if(tested) first = test->tears[0].first;
	else for(int k=0; k<PLACE_COUNT; k++) if(r.places[k].usage>r.places[first].usage) first = (Place)k;
	a.kind = first==PLACE_WALL ? InfillAnswer::WALLS_FIRST : first==PLACE_SKIN ? InfillAnswer::SKIN_FIRST : InfillAnswer::INFILL_FIRST;
	// Coarse blocks make infill too strong: in pieces of sheared grid its first damage came up to 3.5 times too late with 0.55 blocks per
	// line, 2.4 times with 1, 1.8 times with 2 and 1.2 times with 3. So it is only cleared with that much to spare.
	const float late = r.cells_per_line<0.9f ? 4 : r.cells_per_line<1.9f ? 2.5f : r.cells_per_line<2.9f ? 1.8f : 1.25f;
	const float infill = std::max(r.places[PLACE_INFILL].usage, r.places[PLACE_JOINT].usage);
	if(a.kind!=InfillAnswer::INFILL_FIRST&&late*infill>r.places[first].usage) a.kind = InfillAnswer::UNKNOWN;
	// The other way round, a small lead says nothing either: in a hook the infill came first by 11 % with 0.75 blocks per line, and the walls
	// by 42 % with 1. Together that is a factor of 1.6. From 2 to 3 blocks per line, infill and walls shifted by up to 1.2 against each other.
	const float others = std::max(r.places[PLACE_WALL].usage, r.places[PLACE_SKIN].usage);
	const bool close = a.kind==InfillAnswer::INFILL_FIRST&&(r.cells_per_line<1.9f ? 1.6f : 1.2f)*others>infill;
	if(close) a.kind = InfillAnswer::UNKNOWN;
	const char* const finer = tested ? " \"Compare with 100 % filled\" tells more." : r.cells_per_line<1.9f ? " A finer detail level tells more." : " The break test tells more."; // the test has its own blocks
	const std::string at = load(forces*(tested ? test->tears[0].second : 1/r.places[first].usage));
	const char* const does = tested ? "tears" : "is overloaded";
	// what the same shape would hold with 100 %
	double more = 0;
	std::string compare;
	if(tested&&full_test&&full_test->error.empty()&&full_test->peak_load>0&&test->peak_load>0) {
		more = full_test->peak_load/test->peak_load;
		compare = "It holds at most "+load(forces*test->peak_load)+". Filled to 100 % it would hold "+load(forces*full_test->peak_load)+".";
	} else if(full&&full->ok&&!full->weak.empty()&&!r.weak.empty()) {
		more = r.weak[0].usage/full->weak[0].usage;
		compare = "First damage at "+load(forces/r.weak[0].usage)+". Filled to 100 % that would be "+load(forces/full->weak[0].usage)+".";
	}
	if(a.kind==InfillAnswer::INFILL_FIRST) {
		a.title = "The infill is the weak point.";
		a.text = std::string(first==PLACE_JOINT ? "Where the infill meets the walls, the print " : "The infill ")+does+" first, at "+at+".";
		if(more==0||more>=1.1) a.text += " More infill helps.";
	} else if(close) {
		char b[300];
		snprintf(b, sizeof(b), "The infill is overloaded at %s, the rest at %s. With %.1f blocks per line that is too close to say which comes first.%s", load(forces/infill).c_str(), load(forces/others).c_str(), r.cells_per_line, finer);
		a.title = "Can't tell if the infill is enough.";
		a.text = b;
	} else if(a.kind==InfillAnswer::UNKNOWN) {
		char b[300];
		snprintf(b, sizeof(b), " first, at %s. But with %.1f blocks per line the infill comes out too strong. It is overloaded at %s here, in reality up to %.2g times earlier.%s", at.c_str(), r.cells_per_line, load(forces/infill).c_str(), late, finer);
		a.title = "Can't tell if the infill is enough.";
		a.text = std::string(first==PLACE_SKIN ? "A full area over the pockets " : "The walls ")+(first==PLACE_SKIN ? does : tested ? "tear" : "are overloaded")+b;
	} else if(a.kind==InfillAnswer::SKIN_FIRST) {
		a.title = "The top or bottom is the weak point.";
		a.text = "A full area over the pockets "+std::string(does)+" first, at "+at+". More infill supports it better, and more top and bottom layers make it stronger.";
	} else {
		a.title = "The infill is not the weak point.";
		a.text = "The walls "+std::string(tested ? "tear" : "are overloaded")+" first, at "+at+". More walls usually help more than more infill.";
	}
	if(more>0&&tested&&a.kind==InfillAnswer::UNKNOWN) { // what breaks first is open, but what more infill brings isn't
		a.title = more<1.1 ? "More infill brings almost nothing." : "More infill makes it stronger.";
		a.text = compare+" Which part gives way first is too close to say.";
	} else if(!compare.empty()) a.text += " "+compare;
	if(more>0&&more<1.1&&a.kind!=InfillAnswer::UNKNOWN) a.text += " So more infill brings almost nothing.";
	if(a.kind!=InfillAnswer::UNKNOWN&&r.cells_per_pocket>0&&r.cells_per_line<0.9f) { // measured on pieces of infill, compared with much finer blocks
		char b[200];
		snprintf(b, sizeof(b), " Rough: only %.1f blocks per line. The infill comes out too stiff, so it can fail earlier than shown.", r.cells_per_line);
		a.text += b;
	}
	if(!r.fold_checked) a.text += r.cells_per_line<0.9f ? " Not checked with such coarse blocks: if it folds sideways." : " Not included: thin infill walls and tops can buckle earlier.";
	else if(r.folds_first) a.text = "Thin walls or infill buckle at about "+load(forces*r.folds)+", before anything breaks. "+a.text;
	return a;
}
