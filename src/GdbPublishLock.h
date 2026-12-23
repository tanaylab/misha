#ifndef GDBPUBLISHLOCK_H_INCLUDED
#define GDBPUBLISHLOCK_H_INCLUDED

#include <stddef.h>
#include <string>

enum { LOCK_BUSY = 0, LOCK_TAKEN = 1, LOCK_OURS = 2, LOCK_FAILED = -1 };

// Takes the lock on the file at path (created if missing, never through a link) for the holder
// token, without waiting. LOCK_BUSY: another process holds it; LOCK_OURS: this process does;
// LOCK_FAILED: err says why. Once the lock is taken its directory was opened (refresh_dir).
int gdb_trylock(const char *path, const char *token, char *err, size_t errlen);

// Releases the lock if this process holds it for token
void gdb_unlock(const char *path, const char *token);

// An NFS client answers from its cache which file a name leads to, or that there is none. Opening the
// directory makes it ask the server, so that a file opened next is the one last renamed into place there,
// by any host.
void refresh_dir(const std::string &dir);

// The file locked to read, change and write an attributes file, in the directory of that file, where
// a link leads: .attributes.lock for the .attributes of a track, .iattr.lock for the <set>.iattr files
// of a directory and for the .iattr of a set that is a directory. PyMisha locks the same files. They
// are never removed, and readers take no lock.
std::string attributes_lock_path(const std::string &attrs_path);

// Holds the lock of an attributes file while in scope. Waits for another process up to wait seconds;
// raises an error (verror) after that, on a lock that cannot be taken, and on an interrupt.
class AttributesLock {
public:
	AttributesLock(const std::string &attrs_path, double wait);
	~AttributesLock();

private:
	std::string m_path;

	AttributesLock(const AttributesLock &) = delete;
	AttributesLock &operator=(const AttributesLock &) = delete;
};

#endif
