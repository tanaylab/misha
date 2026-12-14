#ifndef SEQUENCEVARPROCESSOR_H_
#define SEQUENCEVARPROCESSOR_H_

#include "TrackExpressionVars.h"
#include "GInterval.h"
#include "GenomeSeqFetch.h"
#include "rdbutils.h"
#include <vector>

class SequenceVarProcessor {
public:
	SequenceVarProcessor(rdb::IntervUtils &iu, GenomeSeqFetch &shared_seqfetch)
		: m_iu(iu), m_shared_seqfetch(shared_seqfetch) {}

	void process_sequence_vars(
		TrackExpressionVars::Track_vars &track_vars,
		const GInterval &interval,
		unsigned idx,
		int64_t edit_row = -1
	);

private:
	rdb::IntervUtils &m_iu;
	GenomeSeqFetch &m_shared_seqfetch;

	// Pre-computed classification of track variables by type.
	// Populated once on first call and reused across subsequent calls.
	bool m_classification_done = false;
	std::vector<TrackExpressionVars::Track_var*> m_kmer_vtracks;
	// the k-mer vtracks without and with edits (together m_kmer_vtracks)
	std::vector<TrackExpressionVars::Track_var*> m_plain_kmer_vtracks;
	std::vector<TrackExpressionVars::Track_var*> m_edited_kmer_vtracks;
	std::vector<TrackExpressionVars::Track_var*> m_pwm_vtracks;
	std::vector<TrackExpressionVars::Track_var*> m_potts_vtracks;
	std::vector<TrackExpressionVars::Track_var*> m_masked_vtracks;
	std::vector<TrackExpressionVars::Track_var*> m_pwm_edit_distance_vtracks;
	std::vector<TrackExpressionVars::Track_var*> m_pwm_lse_edit_distance_vtracks;
	bool m_any_filtered = false;
	// The virtual tracks that read through a fetcher of their own, with edits
	std::vector<TrackExpressionVars::Track_var*> m_edited_vtracks;

	// Before the reads of an iterator interval: gives the fetcher of each virtual track with
	// edits the row of the interval and the piece the virtual track reads of it.
	void set_edit_pieces(const GInterval &interval, int64_t edit_row);

	void classify_track_vars(TrackExpressionVars::Track_vars &track_vars);

	void batch_process_sequence_vtracks(
		std::vector<TrackExpressionVars::Track_var*> &kmer_vtracks,
		const GInterval &interval,
		unsigned idx
	);

	void process_individual_sequence_vars(
		std::vector<TrackExpressionVars::Track_var*> &kmer_vtracks,
		std::vector<TrackExpressionVars::Track_var*> &pwm_vtracks,
		std::vector<TrackExpressionVars::Track_var*> &potts_vtracks,
		std::vector<TrackExpressionVars::Track_var*> &masked_vtracks,
		std::vector<TrackExpressionVars::Track_var*> &pwm_edit_distance_vtracks,
		std::vector<TrackExpressionVars::Track_var*> &pwm_lse_edit_distance_vtracks,
		const GInterval &interval,
		unsigned idx
	);
};

#endif /* SEQUENCEVARPROCESSOR_H_ */

