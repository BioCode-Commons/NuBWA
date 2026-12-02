#ifndef NUBWA_FASTQ_INPUT_H
#define NUBWA_FASTQ_INPUT_H

#include <memory>
#include <zlib.h>

class FastqInput {
public:
    FastqInput(int fd, int threads);
    ~FastqInput();

    explicit operator bool() const { return bool(state); }
    bool clean_eof() const;
    // Thread CPU of the decode thread of a streamed plain gzip input, 0 otherwise.
    // Stops the thread; call only when the parser is done.
    double decode_cpu_seconds();
    static int refill(void *context, gzFile fallback, void *output, unsigned int length);

private:
    struct State;
    std::unique_ptr<State> state;
};

#endif
