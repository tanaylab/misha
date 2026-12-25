#ifndef KMER_COUNTER_H_
#define KMER_COUNTER_H_

#include <string>
#include <vector>

#include "GenomeSeqScorer.h"

class KmerCounter : public GenomeSeqScorer
{
public:
    enum CountMode
    {
        SUM,     // Count total occurrences of kmer
        FRACTION // Calculate fraction of kmer in sequence
    };

    KmerCounter(const std::string &kmer, const std::string &genome_root,
                CountMode mode = SUM, bool extend = true, char strand = 0);

    // Constructor with shared GenomeSeqFetch for caching
    KmerCounter(const std::string &kmer, GenomeSeqFetch* shared_seqfetch,
                CountMode mode = SUM, bool extend = true, char strand = 0);

    // Implement the virtual function from the base class
    double score_interval(const GInterval &interval, const GenomeChromKey &chromkey) override;

    // Batch processing accessors
    const std::string &get_kmer() const { return m_kmer; }
    char get_strand() const { return m_strand; }
    bool get_extend() const { return m_extend; }
    CountMode get_mode() const { return m_mode; }

    // Score from pre-found positions (for batch processing)
    float score_from_positions(const std::vector<size_t> &fwd_positions,
                               const std::vector<size_t> &rev_positions,
                               const GInterval &original_interval,
                               const GInterval &fetch_interval,
                               const GenomeChromKey &chromkey) const;

    // The kmer.frac denominator: anchors in the interval whose k-mer fits in the
    // sequence read for it, counted on each strand scored.
    size_t possible_positions(const GInterval &interval, const GenomeChromKey &chromkey) const;

protected:
    int64_t pattern_length() const override { return (int64_t)m_kmer.length(); }

private:
    std::string m_kmer;
    std::string m_kmer_reversed;
    CountMode m_mode;

    // A base in upper case, and its complement in upper case, as the sequence is compared with the kmer
    unsigned char m_upper[256];
    unsigned char m_rc_upper[256];
    void init_tables();

    // The sequence of the interval being counted
    std::vector<char> m_seq;

    // Counts the kmers of an interval on the strands asked for
    void count_in_interval(const GInterval &fetch_interval, const GenomeChromKey &chromkey,
                            const GInterval &original_interval, bool forward, bool reverse, size_t &count);
};

#endif // KMER_COUNTER_H_