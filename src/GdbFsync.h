#ifndef GDBFSYNC_H_INCLUDED
#define GDBFSYNC_H_INCLUDED

#include <string>
#include <sys/types.h>

// Copies the file at src to dst, with its permission bits that are in mask, and syncs it if sync is true.
// Raises an error (verror) on any failure, and on an interrupt; what was written of dst stays then.
void copy_file(const std::string &src, const std::string &dst, mode_t mask, bool sync);

#endif
