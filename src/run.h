#ifndef NUBWA_RUN_H
#define NUBWA_RUN_H

class BamOutput;
class BamSorter;
struct RunTrace;

struct RunAlignment {
    BamOutput &output;
    RunTrace &trace;
    int decode_threads;
    bool sra;
    BamSorter *sorter;
};

int main_run(int argc, char *argv[]);

#endif
