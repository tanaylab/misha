// A text file written from R in pieces, plain or gzipped, whose failed writes are reported: R's
// gzfile() connections report neither a failed write nor a failed close.

#include <errno.h>
#include <fcntl.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>

#include <zlib.h>

#ifndef R_NO_REMAP
#  define R_NO_REMAP
#endif
#include <R.h>
#include <Rinternals.h>

namespace {

struct Writer {
	int    fd = -1;     // of a plain file
	gzFile gz = NULL;   // of a gzipped one, which owns its descriptor
};

// Closes the file. Returns the errno of a failure, 0 otherwise.
int close_file(Writer &writer)
{
	int err = 0;

	errno = 0;
	if (writer.gz && gzclose(writer.gz) != Z_OK)   // compresses and writes what it holds
		err = errno ? errno : EIO;
	if (writer.fd >= 0 && close(writer.fd))
		err = errno;
	writer.gz = NULL;
	writer.fd = -1;
	return err;
}

void finalize(SEXP ptr)
{
	Writer *writer = (Writer *)R_ExternalPtrAddr(ptr);

	if (writer) {
		close_file(*writer);
		delete writer;
		R_ClearExternalPtr(ptr);
	}
}

Writer *get_writer(SEXP ptr)
{
	Writer *writer = TYPEOF(ptr) == EXTPTRSXP ? (Writer *)R_ExternalPtrAddr(ptr) : NULL;

	if (!writer)
		Rf_error("The file is closed");
	return writer;
}

SEXP error_text(int err)
{
	return err ? Rf_mkString(strerror(err)) : R_NilValue;
}

}

extern "C" {

// Whether the path is that of a file that is not a regular one: a FIFO, a device
SEXP C_gtext_special_file(SEXP _path)
{
	struct stat st;

	if (!Rf_isString(_path) || Rf_length(_path) != 1 || STRING_ELT(_path, 0) == NA_STRING)
		Rf_error("Invalid arguments of C_gtext_special_file");
	return Rf_ScalarLogical(!stat(R_ExpandFileName(Rf_translateChar(STRING_ELT(_path, 0))), &st) && !S_ISREG(st.st_mode));
}

// Opens the file at _path for writing, emptying it. Returns the writer, or the error as a string.
SEXP C_gtext_open(SEXP _path, SEXP _gz)
{
	if (!Rf_isString(_path) || Rf_length(_path) != 1 || STRING_ELT(_path, 0) == NA_STRING)
		Rf_error("Invalid arguments of C_gtext_open");

	SEXP ptr = PROTECT(R_MakeExternalPtr(NULL, R_NilValue, R_NilValue));
	int fd = open(R_ExpandFileName(Rf_translateChar(STRING_ELT(_path, 0))), O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0666);
	int err = fd < 0 ? errno : 0;

	if (!err) {
		Writer *writer = new Writer;

		if (Rf_asLogical(_gz)) {
			writer->gz = gzdopen(fd, "wb");
			if (writer->gz)
				gzbuffer(writer->gz, 1 << 20);
			else {
				err = ENOMEM;
				close(fd);
			}
		} else
			writer->fd = fd;
		R_SetExternalPtrAddr(ptr, writer);
		R_RegisterCFinalizerEx(ptr, finalize, TRUE);
	}
	UNPROTECT(1);
	return err ? error_text(err) : ptr;
}

// Writes the strings one after the other. Returns NULL, or the error as a string.
SEXP C_gtext_write(SEXP _writer, SEXP _text)
{
	Writer *writer = get_writer(_writer);

	if (!Rf_isString(_text))
		Rf_error("Invalid arguments of C_gtext_write");
	for (R_xlen_t i = 0; i < Rf_xlength(_text); ++i) {
		const char *text = Rf_translateChar(STRING_ELT(_text, i));
		size_t left = strlen(text);

		while (left) {
			unsigned size = (unsigned)std::min(left, (size_t)1 << 30);
			errno = 0;
			ssize_t written = writer->gz ? gzwrite(writer->gz, text, size) : write(writer->fd, text, size);

			if (written <= 0 && errno == EINTR && !writer->gz)
				continue;
			if (written <= 0)
				return error_text(errno ? errno : EIO);
			text += written;
			left -= written;
		}
	}
	return R_NilValue;
}

// Closes the file. Returns NULL, or the error as a string: the last bytes may be written only here.
SEXP C_gtext_close(SEXP _writer)
{
	Writer *writer = get_writer(_writer);
	int err = close_file(*writer);

	delete writer;
	R_ClearExternalPtr(_writer);
	return error_text(err);
}

}
