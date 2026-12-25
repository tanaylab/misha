# The BGZF end-of-file block, which bgzip and htslib append
bgzf_eof <- as.raw(c(
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
    0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00
))

# The bytes of data as bgzip writes them: deflate blocks of at most `block` bytes, each a gzip member with a BC
# subfield giving its size, then the BGZF end-of-file block. The deflate data, CRC32 and length of a block are
# those of the gzip member that gzfile() writes, whose header has no optional field.
bgzf_bytes <- function(data, block = 4096) {
    tmp <- tempfile()
    on.exit(unlink(tmp))
    blocks <- lapply(seq(1, length(data), by = block), function(start) {
        con <- gzfile(tmp, "wb")
        writeBin(data[start:min(start + block - 1, length(data))], con)
        close(con)
        gz <- readBin(tmp, "raw", file.size(tmp))
        n <- length(gz)
        stopifnot(gz[4] == as.raw(0))
        bsize <- n - 18 + 25 # the block size - 1: a header of 18 bytes, the deflate data and a trailer of 8
        c(
            as.raw(c(0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00)),
            as.raw(c(bsize %% 256, bsize %/% 256)), gz[11:n]
        )
    })
    c(unlist(blocks), bgzf_eof)
}
