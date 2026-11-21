#include "repeat_prefix.h"

#include <cstdio>
#include <stdexcept>
#include <string>

using namespace repeat_prefix;

static void require(bool value, const char *message)
{
    if (!value) throw std::runtime_error(message);
}

int main(int argc, char **argv)
{
    if (argc != 4) {
        fprintf(stderr, "usage: %s index-prefix mutable-copy invalid-directory-copy\n", argv[0]);
        return 2;
    }
    try {
        struct stat index;
        require(!stat((std::string(argv[1]) + ".bwt.2bit.64").c_str(), &index), "no index");
        Mapping copy;
        require(copy.open(argv[2]) && copy.size() > sizeof(Header), "no valid sidecar");
        Header header;
        memcpy(&header, copy.data(), sizeof(header));

        Annotation valid, malformed;
        require(valid.load(argv[2], header.rows, header.sentinel, index), "valid sidecar rejected");
        Mapping bad;
        require(bad.open(argv[3]) && bad.size() == copy.size(), "no corrupt fixture");
        Header damaged;
        memcpy(&damaged, bad.data(), sizeof(damaged));
        require(crc32_z(0, bad.data() + sizeof(damaged), bad.size() - sizeof(damaged)) == damaged.payload_crc,
                "corrupt fixture does not have a valid CRC");
        require(!malformed.load(argv[3], header.rows, header.sentinel, index),
                "CRC-valid invalid directory accepted");
        const uint64_t sampled = (header.rows - 2) & ~(step - 1);
        const uint64_t pos = sampled + 1;
        const uint64_t mark = valid.seek(pos);
        require(valid.value(pos, mark) >= 0, "could not read valid sample");

        int fd = open(argv[2], O_RDWR | O_CLOEXEC);
        require(fd >= 0, "mutable test copy unavailable");
        require(flock(fd, LOCK_EX | LOCK_NB) && errno == EWOULDBLOCK, "reader lost its shared lock");
        require(!ftruncate(fd, 0), "cannot truncate the disposable sidecar");
        close(fd);
        require(valid.seek(pos) == mark && valid.value(pos, mark) >= 0, "live snapshot changed after truncation");
        printf("CRC-valid invalid-directory fixture rejected before use; immutable snapshot and shared lock verified\n");
    } catch (const std::exception &e) {
        fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
