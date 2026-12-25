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

// Calls again a system call on a file that another host replaced meanwhile: an NFS client that looks
// at the file that is gone gets ESTALE, and finds the new one the next time.
template <typename Call> int retry_stale(Call call)
{
	int err = 0;
	for (int attempt = 0; attempt < 20; ++attempt) {
		err = call();
		if (err != ESTALE)
			break;
	}
	return err;
}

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

}

string staging_name(const string &target)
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

namespace {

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

int read_all(int fd, string &data)
{
	struct stat st;
	size_t size = 0;

	if (fstat(fd, &st))
		return errno;
	data.resize((size_t)st.st_size + 1); // (the end of the file is found without another resize)
	while (1) {
		if (size == data.size())
			data.resize(2 * size);
		ssize_t got = read(fd, &data[size], std::min(data.size() - size, (size_t)1 << 30));
		if (got < 0) {
			if (errno == EINTR)
				continue;
			return errno;
		}
		if (!got)
			break;
		size += got;
	}
	data.resize(size);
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
		// (a mode that is right already is not set again: on a network file system setting it is a request to
		// the server, a quarter of the time of the whole replacement)
		if (((created.st_mode ^ old->st_mode) & 07777) && fchmod(fd, old->st_mode & 07777))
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

int check_writable(const string &path)
{
	return retry_stale([&]() { return access(path.c_str(), W_OK) ? errno : 0; });
}

int replace_file(const string &path, const void *data, size_t size)
{
	string target = link_target(path);
	struct stat old;
	int stat_err = retry_stale([&]() { return stat(target.c_str(), &old) ? errno : 0; });
	bool exists = !stat_err;

	if (stat_err && stat_err != ENOENT)
		return stat_err;
	if (exists) {
		int access_err = check_writable(target);
		if (access_err)
			return access_err;
	}

	string tmp;
	int fd;
	do {
		tmp = staging_name(target);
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

int read_file(const string &path, string &data)
{
	return retry_stale([&]() {
		int fd = open(path.c_str(), O_RDONLY | O_CLOEXEC);
		int err = fd < 0 ? errno : read_all(fd, data);
		if (fd >= 0)
			close(fd);
		return err;
	});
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

// read_file() for R: a raw vector, NULL if there is no such file, or the error as a string.
SEXP C_gread_file(SEXP _path)
{
	if (!Rf_isString(_path) || Rf_length(_path) != 1 || STRING_ELT(_path, 0) == NA_STRING)
		Rf_error("Invalid argument of C_gread_file");

	// (kept from call to call: an allocation that fails in R jumps over a destructor)
	static string s_data;
	int err = read_file(R_ExpandFileName(Rf_translateChar(STRING_ELT(_path, 0))), s_data);
	if (err)
		return err == ENOENT ? R_NilValue : Rf_mkString(strerror(err));

	SEXP res = Rf_allocVector(RAWSXP, s_data.size());
	std::copy(s_data.begin(), s_data.end(), RAW(res));
	return res;
}

}
