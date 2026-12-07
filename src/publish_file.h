#pragma once

#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include "sys_compat.h"

namespace publish_file {

// errno values with which a file system rejects an operation it does not implement, rather than the request.
inline bool unsupported(int error)
{
    return error == EINVAL || error == ENOSYS || error == ENOTSUP || error == EOPNOTSUPP || error == EPERM ||
           error == EXDEV || error == EMLINK;
}

// NUBWA_TEST_PUBLISH=1 behaves like a file system without RENAME_NOREPLACE; 2 also without hard links.
inline int test_level()
{
    const char *level = std::getenv("NUBWA_TEST_PUBLISH");
    return level && (level[0] == '1' || level[0] == '2') && !level[1] ? level[0] - '0' : 0;
}

// Moves FROM to TO on the same file system without ever replacing an existing TO. Returns 0, or an errno
// value (EEXIST when TO exists). Tries, in order:
//   renameat2(RENAME_NOREPLACE): atomic; not implemented by some network file systems (BeeGFS, older NFS);
//   link() and unlink(FROM): atomic; some file systems refuse hard links, or links across directories;
//   claiming TO with O_CREAT | O_EXCL, then rename() over that empty placeholder: TO exists, empty, until the
//   rename, and concurrent publishers still cannot replace each other's file.
inline int move_no_replace(const char *from, const char *to)
{
    const int test = test_level();
    if (test < 1) {
        if (sys_compat::renameat2(AT_FDCWD, from, AT_FDCWD, to, RENAME_NOREPLACE) == 0) return 0;
        if (!unsupported(errno)) return errno;
    }
    if (test < 2) {
        if (link(from, to) == 0) {
            unlink(from);
            return 0;
        }
        if (!unsupported(errno)) return errno;
    }
    const int placeholder = open(to, O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC, 0400);
    if (placeholder < 0) return errno;
    struct stat ours, named;
    // TO is renamed over, or removed, only while it is still this process's placeholder. Another publisher
    // using O_EXCL cannot take the name meanwhile; one that removes our placeholder first is not overwritten
    // unless it does so in the instant between this check and the rename.
    const auto still_ours = [&] {
        return lstat(to, &named) == 0 && named.st_dev == ours.st_dev && named.st_ino == ours.st_ino;
    };
    int error = fstat(placeholder, &ours) == 0 ? 0 : errno;
    if (!error && !still_ours()) error = EEXIST;
    if (!error && rename(from, to) != 0) error = errno;
    if (error && error != EEXIST && still_ours()) unlink(to);
    close(placeholder);
    return error;
}

// fsync() of the directory that holds a published file. Some network file systems do not implement it for
// directories; the file itself was synced before publication, so that is not an error. Returns 0 or errno.
inline int sync_directory(const char *directory)
{
    const int fd = open(directory, O_RDONLY | O_DIRECTORY | O_CLOEXEC);
    if (fd < 0) return errno;
    const int error = fsync(fd) == 0 || unsupported(errno) ? 0 : errno;
    close(fd);
    return error;
}

} // namespace publish_file
