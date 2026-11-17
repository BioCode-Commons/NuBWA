#include "mech_scratch.h"
#include <initializer_list>

int main()
{
    mech_scratch workers[2];
    for (auto &worker : workers) {
        for (auto *buf : {&worker.sa, &worker.sorted, &worker.sort_one}) {
            auto *p = static_cast<unsigned char *>(buf->reserve(31));
            for (int i = 0; i < 31; ++i) p[i] = i + 1;
            p = static_cast<unsigned char *>(buf->reserve(4097, 31));
            for (int i = 0; i < 31; ++i) if (p[i] != i + 1) return 1;
            if (buf->reserve(8) != p) return 2;
        }
    }
    if (workers[0].sa.data == workers[1].sa.data) return 3;
    puts("PASS: independent worker scratch, preserved growth, and small-block reuse");
    return 0;
}
