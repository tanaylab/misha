#include "ReplaceFile.h"

#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/utsname.h>
#include <time.h>
#include <unistd.h>

#include <algorithm>

#include <R.h>
#include <Rinternals.h>

using std::string;

namespace {

string dir_prefix(const string &path)
{
	size_t slash = path.rfind('/');
	return slash == string::npos ? string() : path.substr(0, slash + 1);
}

// .gdb.host_tag() in R
string host_tag()
{
	struct utsname un;
	string host = uname(&un) ? "" : un.nodename;

	host = host.substr(0, host.find('.'));
	for (string::iterator c = host.begin(); c != host.end(); ++c) {
		if (!((*c >= 'a' && *c <= 'z') || (*c >= 'A' && *c <= 'Z') || (*c >= '0' && *c <= '9')))
			*c = '_';
	}
	return host.empty() ? "unknown" : host;
}

string tmp_name(const string &target)
{
	static uint64_t s_count = 0;
	string dir = dir_prefix(target);
	string base = target.substr(dir.size());

	// the name must stay within the 255 bytes a file system allows; a UTF-8 character is not split
	if (base.size() > 50) {
		size_t len = 50;
		while (len && ((unsigned char)base[len] & 0xC0) == 0x80)
			--len;
		base.resize(len);
	}

	struct timespec now;
	clock_gettime(CLOCK_REALTIME, &now);
	char suffix[64];
	snprintf(suffix, sizeof(suffix), "-%ld.%llx", (long)getpid(),
			 (unsigned long long)now.tv_sec * 1000000000ULL + now.tv_nsec + s_count++);
	return dir + "." + base + ".tmp." + host_tag() + suffix;
}

int write_all(int fd, const char *data, size_t size)
{
	while (size) {
		// (a single write() takes less than 2 GiB)
		ssize_t written = write(fd, data, std::min(size, (size_t)1 << 30));
		if (written < 0) {
			if (errno == EINTR)
				continue;
			return errno;
		}
		data += written;
		size -= written;
	}
	return 0;
}

int fill_file(int fd, const void *data, size_t size, const struct stat *old)
{
	int err = write_all(fd, (const char *)data, size);
	if (err)
		return err;

	if (old) {
		struct stat created;
		if (fstat(fd, &created))
			return errno;
		// (fails for a user who is not a member of the group: the file then has the user's group)
		if (created.st_gid != old->st_gid && fchown(fd, (uid_t)-1, old->st_gid)) {}
		if (fchmod(fd, old->st_mode & 07777))
			return errno;
	}

	return fsync(fd) ? errno : 0;
}

}

string link_target(const string &path)
{
	string target = path;

	for (int depth = 0; depth < 40; ++depth) {
		char buf[PATH_MAX];
		ssize_t len = readlink(target.c_str(), buf, sizeof(buf));
		if (len < 0 || len == (ssize_t)sizeof(buf))
			break;
		string link(buf, len);
		target = link[0] == '/' ? link : dir_prefix(target) + link;
	}
	return target;
}

int replace_file(const string &path, const void *data, size_t size)
{
	string target = link_target(path);
	struct stat old;
	bool exists = !stat(target.c_str(), &old);

	if (!exists && errno != ENOENT)
		return errno;
	if (exists && access(target.c_str(), W_OK))
		return errno;

	string tmp;
	int fd;
	do {
		tmp = tmp_name(target);
		fd = open(tmp.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC, 0666);
	} while (fd < 0 && errno == EEXIST);
	if (fd < 0)
		return errno;

	int err = fill_file(fd, data, size, exists ? &old : NULL);
	if (close(fd) && !err)
		err = errno;
	if (!err && rename(tmp.c_str(), target.c_str()))
		err = errno;
	if (err)
		unlink(tmp.c_str());
	return err;
}

extern "C" {

// replace_file() for R: _data is a raw vector. Returns NULL, or the error as a string.
SEXP C_greplace_file(SEXP _path, SEXP _data)
{
	if (!Rf_isString(_path) || Rf_length(_path) != 1 || STRING_ELT(_path, 0) == NA_STRING || TYPEOF(_data) != RAWSXP)
		Rf_error("Invalid arguments of C_greplace_file");

	const char *path = R_ExpandFileName(Rf_translateChar(STRING_ELT(_path, 0)));
	int err = replace_file(path, RAW(_data), XLENGTH(_data));
	return err ? Rf_mkString(strerror(err)) : R_NilValue;
}

}
