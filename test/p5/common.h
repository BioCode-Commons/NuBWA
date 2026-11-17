// Globals normally defined in src/main.cpp (the tests link libbwa.a without main.o).
#pragma once
#include "bwamem.h"
uint64_t proc_freq, prof[LIM_R];
tprof_row tprof[LIM_R];
