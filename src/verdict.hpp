#pragma once
#include "analysis.hpp"
#include <functional>
#include <string>

// "Is my infill enough?" for a G-code that was calculated with its real pockets.
struct InfillAnswer {
	enum Kind { UNKNOWN, WALLS_FIRST, INFILL_FIRST, SKIN_FIRST } kind = UNKNOWN; // UNKNOWN with a title: the blocks are too coarse to tell
	std::string title; // one short sentence
	std::string text;  // what fails first and at which load, what more infill would bring, what isn't included
};
// "forces": sum of all forces in N. The break tests are optional (nullptr), and so is the same part filled to 100 %. "load": writes N as text.
InfillAnswer infill_answer(const Result& real, const Stretch* test, const Result* full, const Stretch* full_test, double forces, const std::function<std::string(double)>& load);
