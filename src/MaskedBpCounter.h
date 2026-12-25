#ifndef MASKED_BP_COUNTER_H_
#define MASKED_BP_COUNTER_H_

#include <string>
#include "GenomeSeqScorer.h"

class MaskedBpCounter : public GenomeSeqScorer
{
public:
    enum CountMode
    {
        COUNT,    // Count total masked base pairs
        FRACTION  // Calculate fraction of masked base pairs
    };

    MaskedBpCounter(const std::string &genome_root, CountMode mode = COUNT);

    // Constructor with shared GenomeSeqFetch for caching
    MaskedBpCounter(GenomeSeqFetch* shared_seqfetch, CountMode mode = COUNT);

    // Implement the virtual function from the base class
    double score_interval(const GInterval &interval, const GenomeChromKey &chromkey) override;

    CountMode get_mode() const { return m_mode; }

protected:
    int64_t pattern_length() const override { return 1; }

private:
    CountMode m_mode;

    // 1 for the bytes that are lower-case letters
    unsigned char m_is_lower[256];
    void init_table();
};

#endif // MASKED_BP_COUNTER_H_
