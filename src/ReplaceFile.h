#ifndef REPLACEFILE_H_INCLUDED
#define REPLACEFILE_H_INCLUDED

#include <cstddef>
#include <string>

// The file that path names, where a link leads if it is one (whether or not that file exists).
std::string link_target(const std::string &path);

// 0 if this user may write the file or directory at path, or the errno that says why not
int check_writable(const std::string &path);

// The hidden name in the same directory that a writer builds the file path in before renaming it into
// place, as .gdb.staging_name() in R gives it: .<name>.tmp.<host>-<pid>.<random>
std::string staging_name(const std::string &path);

// Replaces the file at path, or creates it, with one that holds size bytes of data. The new file is
// written and synced under a hidden name in the same directory, .<name>.tmp.<host>-<pid>.<random>
// (.gdb.staging_name() in R), and renamed into place: a write that fails leaves the old file as it
// was, and a reader finds the old file or the new one in full. The new file keeps the permission bits
// and the group of the old one, an old file that is not writable is refused, and a link is written
// where it leads. Returns 0, or the errno of what failed.
int replace_file(const std::string &path, const void *data, size_t size);

// Reads the file at path in full. Returns 0, or the errno of what failed. A file that another host
// replaces while it is read is gone from an NFS server (ESTALE): the new one is read then.
int read_file(const std::string &path, std::string &data);

#endif
