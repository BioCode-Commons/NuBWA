#pragma once

// System calls newer than the oldest supported C library: glibc added the renameat2() wrapper in 2.28 and
// copy_file_range() in 2.27 (RHEL 7 has 2.17). These call the kernel directly, so NuBWA builds with any glibc;
// on a kernel without the call they fail with ENOSYS, which every caller treats as "not supported".
#include <cerrno>
#include <fcntl.h>
#include <sys/syscall.h>
#include <sys/types.h>
#include <unistd.h>

#ifndef RENAME_NOREPLACE
#define RENAME_NOREPLACE (1 << 0)
#endif

namespace sys_compat {

inline int renameat2(int old_dir, const char *old_path, int new_dir, const char *new_path, unsigned flags)
{
#ifdef SYS_renameat2
    return int(syscall(SYS_renameat2, old_dir, old_path, new_dir, new_path, flags));
#else
    errno = ENOSYS;
    return -1;
#endif
}

inline ssize_t copy_file_range(int in, off_t *in_offset, int out, off_t *out_offset, size_t length, unsigned flags)
{
#ifdef SYS_copy_file_range
    return ssize_t(syscall(SYS_copy_file_range, in, in_offset, out, out_offset, length, flags));
#else
    errno = ENOSYS;
    return -1;
#endif
}

} // namespace sys_compat
