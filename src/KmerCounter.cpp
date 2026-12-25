#include "KmerCounter.h"
#include "GenomeUtils.h"
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <limits>

KmerCounter::KmerCounter(const std::string &kmer, const std::string &genome_root,
                        CountMode mode, bool extend, char strand)
    : GenomeSeqScorer(genome_root, extend, strand), m_kmer(kmer), m_mode(mode)
{
    // Validate kmer
    if (m_kmer.empty())
    {
        rdb::verror("Kmer string cannot be empty");
    }

    // Convert kmer to uppercase
    std::transform(m_kmer.begin(), m_kmer.end(), m_kmer.begin(),
                   [](unsigned char c) { return std::toupper(c); });
    m_kmer_reversed.assign(m_kmer.rbegin(), m_kmer.rend());
    init_tables();
}

KmerCounter::KmerCounter(const std::string &kmer, GenomeSeqFetch* shared_seqfetch,
                        CountMode mode, bool extend, char strand)
    : GenomeSeqScorer(shared_seqfetch, extend, strand), m_kmer(kmer), m_mode(mode)
{
    // Validate kmer
    if (m_kmer.empty())
    {
        rdb::verror("Kmer string cannot be empty");
    }

    // Convert kmer to uppercase
    std::transform(m_kmer.begin(), m_kmer.end(), m_kmer.begin(),
                   [](unsigned char c) { return std::toupper(c); });
    m_kmer_reversed.assign(m_kmer.rbegin(), m_kmer.rend());
    init_tables();
}

void KmerCounter::init_tables()
{
    for (int c = 0; c < 256; c++)
    {
        m_upper[c] = static_cast<unsigned char>(std::toupper(c));
        m_rc_upper[c] = static_cast<unsigned char>(
            std::toupper(static_cast<unsigned char>(basepair2complementary(static_cast<char>(c)))));
    }
}

double KmerCounter::score_interval(const GInterval &interval, const GenomeChromKey &chromkey)
{
    // Safety check - shouldn't happen due to constructor validation
    if (m_kmer.empty())
    {
        return std::numeric_limits<float>::quiet_NaN();
    }

    // Calculate appropriate interval based on extension setting
    GInterval fetch_interval = calculate_expanded_interval(interval, chromkey, m_kmer.length());

    // The counts of the strands requested, from one read of the forward strand
    size_t total_count = 0;
    count_in_interval(fetch_interval, chromkey, interval, m_strand == 0 || m_strand == 1,
                      m_strand == 0 || m_strand == -1, total_count);

    // Return appropriate value based on mode
    if (m_mode == FRACTION)
    {
        size_t valid_positions = possible_positions(interval, chromkey);
        return valid_positions > 0 ? static_cast<float>(total_count) / valid_positions : 0.0f;
    }
    else
    {
        // Return the raw count
        return static_cast<float>(total_count);
    }
}

size_t KmerCounter::possible_positions(const GInterval &interval, const GenomeChromKey &chromkey) const
{
    // With extend the read runs k-1 bases past the end (clipped at the
    // chromosome end), so every anchor in the interval can fit; without it the
    // last k-1 anchors cannot.
    const int64_t k = static_cast<int64_t>(m_kmer.length());
    const int64_t read_end = std::min(static_cast<int64_t>(interval.end) + read_extension(),
                                      static_cast<int64_t>(chromkey.get_chrom_size(interval.chromid)));
    const int64_t fit_end = std::min(static_cast<int64_t>(interval.end), read_end - k + 1);
    const size_t per_strand = fit_end > interval.start ? static_cast<size_t>(fit_end - interval.start) : 0;
    return m_strand == 0 ? 2 * per_strand : per_strand;
}

// The number of starts in [from, to) at which the bases of seq, read through table, spell pattern
// (k bytes); to + k - 1 is at most the length of seq
static size_t count_matches(const unsigned char *seq, const unsigned char *table, const unsigned char *pattern,
                            size_t k, size_t from, size_t to)
{
    if (from >= to)
        return 0;

    // The last bytes of the pattern (up to 8) are compared as one number that slides along the sequence;
    // the bytes of a longer pattern before them are compared where those match
    const size_t tail = std::min<size_t>(k, 8);
    const size_t head = k - tail;
    const uint64_t mask = tail == 8 ? ~uint64_t(0) : ((uint64_t(1) << (8 * tail)) - 1);
    uint64_t key = 0;
    for (size_t j = head; j < k; j++)
        key = (key << 8) | pattern[j];

    size_t count = 0;
    uint64_t window = 0;
    const unsigned char *p = seq + from + head;      // the tail of the start `from`
    for (size_t j = 0; j + 1 < tail; j++)
        window = (window << 8) | table[p[j]];
    p += tail - 1;
    if (head == 0)
    {
        for (size_t pos = from; pos < to; pos++, p++)
        {
            window = (window << 8) | table[*p];
            count += (window & mask) == key;
        }
        return count;
    }
    for (size_t pos = from; pos < to; pos++, p++)
    {
        window = (window << 8) | table[*p];
        if ((window & mask) != key)
            continue;
        size_t j = 0;
        while (j < head && table[seq[pos + j]] == pattern[j])
            j++;
        count += j == head;
    }
    return count;
}

void KmerCounter::count_in_interval(const GInterval &fetch_interval, const GenomeChromKey &chromkey,
                                   const GInterval &original_interval, bool forward, bool reverse, size_t &count)
{
    count = 0;
    try
    {
        GInterval forward_interval = fetch_interval;
        forward_interval.strand = 1;
        m_seqfetch_ptr->read_interval(forward_interval, chromkey, m_seq);

        // If sequence is too short to contain even one kmer
        const size_t len = m_seq.size();
        const size_t kmer_len = m_kmer.length();
        if (len < kmer_len)
        {
            return;
        }

        // Calculate the relative position in the fetched sequence that corresponds
        // to the start of the original interval
        size_t original_start_pos = 0;
        if (fetch_interval.start < original_interval.start)
        {
            original_start_pos = original_interval.start - fetch_interval.start;
        }

        // Calculate the end position in the fetched sequence that corresponds
        // to the end of the original interval
        size_t original_end_pos = len;
        if (fetch_interval.end > original_interval.end)
        {
            original_end_pos = original_end_pos - (fetch_interval.end - original_interval.end);
        }

        // Ensure positions are within valid range: only kmers that start within the original interval
        // and fit in the sequence are counted
        original_end_pos = std::min(original_end_pos, len - kmer_len + 1);
        if (original_start_pos >= original_end_pos)
        {
            return;
        }

        const unsigned char *seq = reinterpret_cast<const unsigned char *>(m_seq.data());
        const unsigned char *kmer = reinterpret_cast<const unsigned char *>(m_kmer.data());

        // Forward strand: the kmer in the sequence, whatever its case
        if (forward)
        {
            count += count_matches(seq, m_upper, kmer, kmer_len, original_start_pos, original_end_pos);
        }

        // Reverse strand: the kmer in the reverse complement of the sequence read, at the same offsets
        // from its start. It lies there at offset pos where the sequence read spells, base by base
        // complemented, the reversed kmer at offset len - kmer_len - pos.
        if (reverse)
        {
            count += count_matches(seq, m_rc_upper, reinterpret_cast<const unsigned char *>(m_kmer_reversed.data()),
                                   kmer_len, len - kmer_len - (original_end_pos - 1),
                                   len - kmer_len - original_start_pos + 1);
        }
    }
    catch (TGLException &e)
    {
        if (GenomeSeqFetch::is_fasta_read_error(e))
            throw;
        count = 0;
    }
    catch (std::exception &e)
    {
        // Catch any other standard exceptions
        count = 0;
    }
}

float KmerCounter::score_from_positions(const std::vector<size_t> &fwd_positions,
                                        const std::vector<size_t> &rev_positions,
                                        const GInterval &original_interval,
                                        const GInterval &fetch_interval,
                                        const GenomeChromKey &chromkey) const
{
    // Calculate the bounds within the fetched sequence that correspond to the original interval
    size_t original_start_pos = 0;
    if (fetch_interval.start < original_interval.start) {
        original_start_pos = original_interval.start - fetch_interval.start;
    }

    size_t original_end_pos = fetch_interval.end - fetch_interval.start;
    if (fetch_interval.end > original_interval.end) {
        original_end_pos = original_end_pos - (fetch_interval.end - original_interval.end);
    }

    size_t kmer_len = m_kmer.length();

    // Count positions based on strand parameter
    size_t total_count = 0;

    // Count forward strand if needed
    if (m_strand == 0 || m_strand == 1) {
        size_t fwd_count = 0;
        for (size_t pos : fwd_positions) {
            if (pos >= original_start_pos && pos < original_end_pos) {
                fwd_count++;
            }
        }
        total_count += fwd_count;
    }

    // Count reverse strand if needed
    if (m_strand == 0 || m_strand == -1) {
        // rev_positions index the reverse complement of fetch_interval. Anchor a
        // match at its genomic start, forward offset fetch_len - pos - kmer_len,
        // as the forward strand and count_in_interval() do.
        const size_t fetch_len = fetch_interval.end - fetch_interval.start;
        size_t rev_count = 0;
        for (size_t pos : rev_positions) {
            const size_t fwd_pos = fetch_len - pos - kmer_len;
            if (fwd_pos >= original_start_pos && fwd_pos < original_end_pos) {
                rev_count++;
            }
        }
        total_count += rev_count;
    }

    // Return based on mode
    if (m_mode == FRACTION) {
        const size_t total_possible_positions = possible_positions(original_interval, chromkey);
        return total_possible_positions > 0 ? static_cast<float>(total_count) / total_possible_positions : 0.0f;
    } else {
        return static_cast<float>(total_count);
    }
}