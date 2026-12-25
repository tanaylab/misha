#include <cinttypes>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <limits>
#include <sys/stat.h>
#include <unistd.h>
#include <unordered_set>

#include "rdbutils.h"

#ifndef R_NO_REMAP
#  define R_NO_REMAP
#endif
#include <R.h>
#include <Rinternals.h>

#include "GenomeTrack.h"
#include "GenomeTrackArrays.h"
#include "GenomeTrackComputed.h"
#include "GenomeTrackFixedBin.h"
#include "TrackNameIndex.h"
#include "GenomeTrackRects.h"
#include "GenomeTrackSparse.h"
#include "TrackExpressionVars.h"
#include "TrackExpression2DIterator.h"
#include "TrackExpressionParams.h"
#include "GenomeSeqFetch.h"
#include "ReadAhead.h"
#include "TrackVarProcessor.h"
#include "IntervVarProcessor.h"
#include "ValueVarProcessor.h"
#include "SequenceVarProcessor.h"

namespace {
// Parse direction parameter from R params list. Returns ABOVE or BELOW.
PWMEditDistanceScorer::Direction parse_direction_param(SEXP rparams, const std::string& vtrack) {
    using rdb::verror;
    PWMEditDistanceScorer::Direction direction = PWMEditDistanceScorer::Direction::ABOVE;
    if (Rf_isNewList(rparams)) {
        int dir_idx = TrackExprParams::findListElementIndex(rparams, "direction");
        if (dir_idx >= 0) {
            SEXP rdir = VECTOR_ELT(rparams, dir_idx);
            if (!Rf_isNull(rdir)) {
                if (Rf_isString(rdir) && Rf_length(rdir) == 1) {
                    std::string dir_str = CHAR(STRING_ELT(rdir, 0));
                    if (dir_str == "above") {
                        direction = PWMEditDistanceScorer::Direction::ABOVE;
                    } else if (dir_str == "below") {
                        direction = PWMEditDistanceScorer::Direction::BELOW;
                    } else {
                        verror("direction parameter must be \"above\" or \"below\" for vtrack %s", vtrack.c_str());
                    }
                } else {
                    verror("direction parameter must be a single string (\"above\" or \"below\") for vtrack %s", vtrack.c_str());
                }
            }
        }
    }
    return direction;
}
} // anonymous namespace

const char *TrackExpressionVars::Track_var::FUNC_NAMES[TrackExpressionVars::Track_var::NUM_FUNCS] = {
	"avg", "min", "max", "nearest", "stddev", "sum", "lse", "quantile",
	"global.percentile", "global.percentile.min", "global.percentile.max",
	"weighted.sum", "area", "pwm", "pwm.max", "pwm.max.pos", "pwm.count", "kmer.count", "kmer.frac",
    "masked.count", "masked.frac",
    "max.pos.abs", "max.pos.relative", "min.pos.abs", "min.pos.relative",
    "exists", "size", "sample", "sample.pos.abs", "sample.pos.relative",
    "first", "first.pos.abs", "first.pos.relative", "last", "last.pos.abs", "last.pos.relative",
    "pwm.edit_distance", "pwm.edit_distance.pos", "pwm.max.edit_distance",
    "pwm.edit_distance.lse", "pwm.edit_distance.lse.pos",
    "pwm.n_mutations",
    // Indexed by Track_var::Val_func, so these stay in enum order and stay
    // LAST - see the note on the enum itself.
    "potts", "potts.max", "potts.max.pos", "potts.count"};

const char *TrackExpressionVars::Interv_var::FUNC_NAMES[TrackExpressionVars::Interv_var::NUM_FUNCS] = { "distance", "distance.center", "distance.edge", "coverage", "neighbor.count" };

const char *TrackExpressionVars::Value_var::FUNC_NAMES[TrackExpressionVars::Value_var::NUM_FUNCS] = {
	"avg", "min", "max", "stddev", "sum", "lse", "quantile",
	"nearest",
	"exists", "size",
	"first", "last", "sample",
	"first.pos.abs", "first.pos.relative",
	"last.pos.abs", "last.pos.relative",
	"sample.pos.abs", "sample.pos.relative",
	"min.pos.abs", "min.pos.relative",
	"max.pos.abs", "max.pos.relative",
	"weighted.sum"
};

using namespace rdb;

namespace {
shared_ptr<GenomeTrack> create_and_init_1d_track(const string &filename, int chromid, GenomeTrack::Type type)
{
	shared_ptr<GenomeTrack> track;

	if (type == GenomeTrack::FIXED_BIN) {
		auto t = make_shared<GenomeTrackFixedBin>();
		t->init_read(filename.c_str(), chromid);
		track = t;
	} else if (type == GenomeTrack::SPARSE) {
		auto t = make_shared<GenomeTrackSparse>();
		t->init_read(filename.c_str(), chromid);
		track = t;
	} else if (type == GenomeTrack::ARRAYS) {
		auto t = make_shared<GenomeTrackArrays>();
		t->init_read(filename.c_str(), chromid);
		track = t;
	}

	return track;
}

bool supports_shared_1d_backend(GenomeTrack::Type type)
{
	return type == GenomeTrack::FIXED_BIN || type == GenomeTrack::SPARSE;
}

bool is_shared_1d_backend_enabled()
{
	SEXP opt = Rf_GetOption1(Rf_install("gshared.track.backend"));
	if (Rf_isNull(opt))
		return false;
	return Rf_asLogical(opt) == 1;
}

shared_ptr<GenomeTrack> create_dependent_1d_track(GenomeTrack::Type type, const shared_ptr<GenomeTrack> &master_track)
{
	if (type == GenomeTrack::FIXED_BIN) {
		GenomeTrackFixedBin *master = dynamic_cast<GenomeTrackFixedBin *>(master_track.get());
		if (!master)
			return shared_ptr<GenomeTrack>();

		auto dependent = make_shared<GenomeTrackFixedBin>();
		dependent->set_master_obj(master);
		return dependent;
	}

	if (type == GenomeTrack::SPARSE) {
		GenomeTrackSparse *master = dynamic_cast<GenomeTrackSparse *>(master_track.get());
		if (!master)
			return shared_ptr<GenomeTrack>();

		auto dependent = make_shared<GenomeTrackSparse>();
		dependent->set_master_obj(master);
		return dependent;
	}

	return shared_ptr<GenomeTrack>();
}

}  // namespace


TrackExpressionVars::TrackExpressionVars(rdb::IntervUtils &iu) :
	m_iu(iu)
{
	m_imdfs1d.reserve(10000);
	m_imdfs2d.reserve(10000);
	m_track_n_imdfs.reserve(10000);
	m_groot = get_groot(m_iu.get_env());
	m_shared_seqfetch.set_seqdir(m_groot + "/seq");
	m_track_processor = std::make_unique<TrackVarProcessor>();
	m_interv_processor = std::make_unique<IntervVarProcessor>(iu);
	m_value_processor = std::make_unique<ValueVarProcessor>();
	m_sequence_processor = std::make_unique<SequenceVarProcessor>(iu, m_shared_seqfetch);
	// The edits by iterator row that gextract() left are this call's from here on, whether or not
	// these expressions read them: a query started by R code of the scan does not find them.
	m_iu.row_edits();
}

void TrackExpressionVars::set_substitution(const SeqSubstitution &sub)
{
	if (sub == m_substitution)
		return;
	m_substitution = sub;
	m_shared_seqfetch.set_substitution(sub);
	// The pwm and potts scorers keep scores of earlier reads between calls.
	for (Track_var &var : m_track_vars) {
		if (var.pwm_scorer)
			var.pwm_scorer->invalidate_cache();
		if (var.potts_scorer)
			var.potts_scorer->invalidate_cache();
	}
}

// The columns of a table of literal edits: starts and ends (numeric) and the bases (strings)
namespace {
struct EditColumns {
	SEXP     starts, ends, seqs;
	R_xlen_t num;

	EditColumns(SEXP redits, const string &vtrack) {
		if (!Rf_isVectorList(redits))
			verror("Virtual track %s: invalid format of the edits", vtrack.c_str());
		starts = get_rvector_col(redits, "start", vtrack.c_str(), false);
		ends = get_rvector_col(redits, "end", vtrack.c_str(), false);
		seqs = get_rvector_col(redits, "seq", vtrack.c_str(), false);
		if (!Rf_isReal(starts) || !Rf_isReal(ends) || !Rf_isString(seqs) ||
			Rf_xlength(starts) != Rf_xlength(seqs) || Rf_xlength(ends) != Rf_xlength(seqs))
			verror("Virtual track %s: invalid format of the edits", vtrack.c_str());
		num = Rf_xlength(seqs);
	}

	int64_t start(R_xlen_t i) const { return (int64_t)REAL(starts)[i]; }
	int64_t end(R_xlen_t i) const { return (int64_t)REAL(ends)[i]; }
	const char *bases(R_xlen_t i) const { return CHAR(STRING_ELT(seqs, i)); }
};
}  // namespace

// The literal edits of this query for a virtual track whose edits are a table by iterator row
// (row, 0-based, start, end, seq), which gextract() made for this call (IntervUtils::row_edits).
// R_NilValue when the query made none: it cannot apply the table, and init() refuses it.
SEXP TrackExpressionVars::vtrack_row_edits(const string &vtrack)
{
	SEXP rall = m_iu.row_edits();
	SEXP rrows = Rf_isNull(rall) ? R_NilValue : get_rvector_col(rall, vtrack.c_str(), "GVTRACK_ROW_EDITS", false);
	if (Rf_isNull(rrows) && m_unresolved_row_edits.empty())
		m_unresolved_row_edits = vtrack;
	return rrows;
}

// The fetcher a sequence virtual track reads through: the shared one, or one of its own that
// carries the virtual track's edits. The virtual track holds them as a list element "edits": for
// edits.by "chrom", literal edits (chrom, start, end, seq) against the genome; for edits.by "row",
// a table by iterator row, whose literal edits for this query are vtrack_row_edits().
GenomeSeqFetch *TrackExpressionVars::vtrack_seqfetch(Track_var &var, SEXP rvtrack, const string &vtrack)
{
	var.seqfetch = &m_shared_seqfetch;
	SEXP redits = get_rvector_col(rvtrack, "edits", vtrack.c_str(), false);
	if (Rf_isNull(redits))
		return var.seqfetch;

	SEXP rby = get_rvector_col(rvtrack, "edits.by", vtrack.c_str(), false);
	if (!Rf_isString(rby) || Rf_length(rby) != 1)
		verror("Virtual track %s: invalid format of the edits", vtrack.c_str());
	const bool by_row = !strcmp(CHAR(STRING_ELT(rby, 0)), "row");

	// left 0, right 1, center 2; without an anchor every edit keeps the length
	SEXP ranchor = get_rvector_col(rvtrack, "anchor", vtrack.c_str(), false);
	int anchor = 0;
	if (Rf_isString(ranchor) && Rf_length(ranchor) == 1) {
		const char *a = CHAR(STRING_ELT(ranchor, 0));
		anchor = !strcmp(a, "right") ? 1 : !strcmp(a, "center") ? 2 : 0;
	}

	m_edit_seqfetches.emplace_back(new GenomeSeqFetch());
	GenomeSeqFetch *fetch = m_edit_seqfetches.back().get();
	fetch->set_seqdir(m_groot + "/seq");
	var.seqfetch = fetch;
	var.has_edits = true;

	string why;
	if (by_row) {
		SEXP rrows = vtrack_row_edits(vtrack);
		if (Rf_isNull(rrows))
			return fetch;
		const EditColumns cols(rrows, vtrack);
		SEXP rrow = get_rvector_col(rrows, "row", vtrack.c_str(), false);
		if (!Rf_isReal(rrow) || Rf_xlength(rrow) != cols.num)
			verror("Virtual track %s: invalid format of the edits", vtrack.c_str());
		if (!cols.num)
			return fetch;
		// the virtual tracks that were given one table read one copy of it
		std::shared_ptr<const SeqRowEdits> &edits = m_row_edit_tables[rrows];
		if (!edits) {
			vector<int64_t> row(cols.num), start(cols.num), end(cols.num);
			vector<char> chars;
			vector<uint32_t> at(cols.num + 1);
			for (R_xlen_t i = 0; i < cols.num; ++i) {
				const char *s = cols.bases(i);
				const size_t len = strlen(s);
				if ((uint64_t)cols.num >= UINT32_MAX || chars.size() + len >= UINT32_MAX)
					verror("Virtual track %s: too many edits by row, or too many bases in them", vtrack.c_str());
				row[i] = (int64_t)REAL(rrow)[i];
				start[i] = cols.start(i);
				end[i] = cols.end(i);
				at[i] = (uint32_t)chars.size();
				chars.insert(chars.end(), s, s + len);
			}
			at[cols.num] = (uint32_t)chars.size();
			auto table = std::make_shared<SeqRowEdits>();
			try {
				table->set(row.data(), start.data(), end.data(), std::move(chars), std::move(at));
			} catch (TGLException &e) {
				why = e.msg();
			}
			if (!why.empty())
				verror("Virtual track %s: %s", vtrack.c_str(), why.c_str());
			edits = std::move(table);
		}
		fetch->set_row_edits(edits, anchor);
		m_has_row_edits = true;
		return fetch;
	}

	const EditColumns cols(redits, vtrack);
	SEXP rchroms = get_rvector_col(redits, "chrom", vtrack.c_str(), false);
	if (!Rf_isString(rchroms) || Rf_xlength(rchroms) != cols.num)
		verror("Virtual track %s: invalid format of the edits", vtrack.c_str());
	const GenomeChromKey &chromkey = m_iu.get_chromkey();
	vector<SeqEdits> edits(chromkey.get_num_chroms());
	for (R_xlen_t i = 0; i < cols.num; ++i) {
		const char *chrom = CHAR(STRING_ELT(rchroms, i));
		const int chromid = chromkey.find_chromid(chrom);
		if (chromid < 0)
			verror("Virtual track %s: edits on chromosome %s, which is not in the genome", vtrack.c_str(), chrom);
		if (cols.start(i) < 0 || cols.end(i) > (int64_t)chromkey.get_chrom_size(chromid))
			verror("Virtual track %s: an edit is not inside its chromosome in the current genome", vtrack.c_str());
		edits[chromid].add(cols.start(i), cols.end(i), cols.bases(i));
	}
	try {
		for (SeqEdits &e : edits)
			e.finish();
	} catch (TGLException &e) {
		why = e.msg();
	}
	if (!why.empty())
		verror("Virtual track %s: %s", vtrack.c_str(), why.c_str());
	fetch->set_edits(std::move(edits), anchor);
	return fetch;
}

extern "C" {

// The names of the virtual tracks that the track expressions `_exprs` hold, as the scan finds them
// (TrackNameIndex::find_names over the virtual tracks of the current directory).
SEXP C_gexpr_vtracks(SEXP _exprs, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_exprs))
			verror("Track expressions must be strings");

		SEXP gvtracks = rprotect_ptr(find_in_misha(_envir, "GVTRACKS"));
		SEXP names = R_NilValue;
		if (gvtracks != R_UnboundValue && Rf_isVectorList(gvtracks)) {
			SEXP gwds = Rf_getAttrib(gvtracks, R_NamesSymbol);
			const char *gwd = get_gwd(_envir);
			for (int i = 0; Rf_isString(gwds) && i < Rf_length(gwds) && i < Rf_length(gvtracks); ++i) {
				if (!strcmp(gwd, CHAR(STRING_ELT(gwds, i))))
					names = Rf_getAttrib(VECTOR_ELT(gvtracks, i), R_NamesSymbol);
			}
		}

		vector<bool> held;
		R_xlen_t num = 0;
		if (Rf_isString(names)) {
			const TrackNameIndex index(names);
			vector<int> found;
			held.resize(Rf_xlength(names), false);
			for (R_xlen_t i = 0; i < Rf_xlength(_exprs); ++i) {
				index.find_names(CHAR(STRING_ELT(_exprs, i)), names, found);
				for (int pos : found) {
					num += !held[pos];
					held[pos] = true;
				}
			}
		}

		SEXP answer = rprotect_ptr(RSaneAllocVector(STRSXP, num));
		R_xlen_t at = 0;
		for (size_t pos = 0; pos < held.size(); ++pos) {
			if (held[pos])
				SET_STRING_ELT(answer, at++, STRING_ELT(names, pos));
		}
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

}

TrackExpressionVars::~TrackExpressionVars()
{
	for (Track_vars::iterator ivar = m_track_vars.begin(); ivar != m_track_vars.end(); ivar++)
		runprotect(ivar->rvar);
	for (Interv_vars::iterator ivar = m_interv_vars.begin(); ivar != m_interv_vars.end(); ivar++)
		runprotect(ivar->rvar);
	for (Value_vars::iterator ivar = m_value_vars.begin(); ivar != m_value_vars.end(); ivar++)
		runprotect(ivar->rvar);
	for (Function_var &var : m_function_vars)
		runprotect(var.rvar);
}

void TrackExpressionVars::parse_exprs(const vector<string> &track_exprs)
{
	enum { TRACK, VTRACK, NUM_VAR_TYPES };

	SEXP rtracknames[NUM_VAR_TYPES] = { R_NilValue, R_NilValue };
	SEXP gvtracks = R_NilValue;
	SEXP vtracks = R_NilValue;
	SEXP gwds = R_NilValue;

    // retrieve track names (split nested calls and protect environment)
    rtracknames[TRACK] = rprotect_ptr(find_in_misha(m_iu.get_env(), "GTRACKS"));

	// retrieve virtual track names (it's more complex since virtual track names are burried in a list of lists)
    rtracknames[VTRACK] = R_NilValue;
    gvtracks = rprotect_ptr(find_in_misha(m_iu.get_env(), "GVTRACKS"));

    if (!Rf_isNull(gvtracks) && !Rf_isSymbol(gvtracks)) { 
        gwds = rprotect_ptr(Rf_getAttrib(gvtracks, R_NamesSymbol));

		if (!Rf_isVector(gvtracks) || (Rf_length(gvtracks) && !Rf_isString(gwds)) || Rf_length(gwds) != Rf_length(gvtracks))
			verror("Invalid format of GVTRACKS variable.\n"
				"To continue working with virtual tracks please remove this variable from the environment.");

        const char *gwd = get_gwd(m_iu.get_env());

		for (int i = 0; i < Rf_length(gwds); ++i) {
			if (!strcmp(gwd, CHAR(STRING_ELT(gwds, i)))) {
                vtracks = VECTOR_ELT(gvtracks, i);
                SEXP vtracknames = Rf_getAttrib(vtracks, R_NamesSymbol);

				if (!Rf_isVector(vtracks) || (Rf_length(vtracks) && !Rf_isString(vtracknames)) || Rf_length(vtracknames) != Rf_length(vtracks))
					verror("Invalid format of GVTRACKS variable.\n"
						"To continue working with virtual tracks please remove this variable from the environment.");

                rtracknames[VTRACK] = vtracknames;
			}
		}
	}
    // Done with the gwd names. rtracknames[TRACK] and gvtracks stay protected until
    // the loop below finishes with them: it reads STRING_ELT(rtracknames[TRACK], ..)
    // and VECTOR_ELT(vtracks, ..) - vtracks being an element of gvtracks, and
    // rtracknames[VTRACK] an attribute of vtracks - while add_track_var() and
    // add_vtrack_var() allocate in between.
    //
    // Named unprotects, not a count: rprotect_ptr() is a no-op on R_NilValue (an
    // absent GVTRACKS, or a list with no names), so the number actually pushed here
    // is 0, 1, 2 or 3 depending on the database, and add_*_var() below protects
    // objects of its own that must outlive this function.
    runprotect(gwds);

	// The names each expression holds, in the order of GTRACKS and then of the virtual tracks. The
	// GTRACKS index is held here: add_*_var() may ask for it again.
	const shared_ptr<const TrackNameIndex> track_index = TrackNameIndex::gtracks(rtracknames[TRACK]);
	unique_ptr<TrackNameIndex> vtrack_index;
	if (Rf_isString(rtracknames[VTRACK]))
		vtrack_index.reset(new TrackNameIndex(rtracknames[VTRACK]));
	vector<int> found;

	for (vector<string>::const_iterator iexpr = track_exprs.begin(); iexpr != track_exprs.end(); ++iexpr) {
		for (int var_type = 0; var_type < NUM_VAR_TYPES; ++var_type) {
			if (!Rf_isString(rtracknames[var_type]))
				continue;

			(var_type == TRACK ? *track_index : *vtrack_index).find_names(*iexpr, rtracknames[var_type], found);
			for (int itrack : found) {
				string track = CHAR(STRING_ELT(rtracknames[var_type], itrack));
				if (var_type == TRACK)
					add_track_var(track);
				else
					add_vtrack_var(track, VECTOR_ELT(vtracks, itrack));
			}
		}
	}

	runprotect(gvtracks);
	runprotect(rtracknames[TRACK]);

	for (Interv_vars::iterator ivar = m_interv_vars.begin(); ivar != m_interv_vars.end(); ++ivar) {
		ivar->siinterv = ivar->sintervs.begin();
		// Only neighbor.count still uses the expanded list (sorted by start); the
		// distance family now queries the nearest-neighbor index instead.
		if (ivar->val_func == Interv_var::NEIGHBOR_COUNT)
			ivar->eiinterv = ivar->eintervs.begin();
	}

	// Value vars don't need initialization - they use track objects
}

void TrackExpressionVars::parse_imdf(SEXP rvtrack, const string &vtrack, Iterator_modifier1D *imdf1d, Iterator_modifier2D *imdf2d)
{
	SEXP rimdf = get_rvector_col(rvtrack, "itr", vtrack.c_str(), false);

	if (Rf_isNull(rimdf))
		return;

	string vname = vtrack + "$itr";

	SEXP rtype = get_rvector_col(rimdf, "type", vname.c_str(), true);

	if (!Rf_isString(rtype) || Rf_length(rtype) != 1)
		verror("Invalid format of virtual track %s", vtrack.c_str());

	string type(CHAR(STRING_ELT(rtype, 0)));
	transform(type.begin(), type.end(), type.begin(), ::tolower);

	if (type == "1d") {
		if (!imdf1d)
			verror("Virtual track %s: 1D iterator modifier cannot be used with source that supports only 2D iterators", vtrack.c_str());

		SEXP rdim = get_rvector_col(rimdf, "dim", vname.c_str(), false);

		if (Rf_isNull(rdim))
			imdf1d->dim = Iterator_modifier1D::DIM_NONE;
		else {
			if (!(Rf_isReal(rdim) || Rf_isInteger(rdim)) || Rf_length(rdim) != 1)
				verror("Virtual track %s: invalid dimension projection of iterator modifier", vtrack.c_str());

			double dim = Rf_isReal(rdim) ? REAL(rdim)[0] : INTEGER(rdim)[0];

			if (!dim)
				imdf1d->dim = Iterator_modifier1D::DIM_NONE;
			else if (dim == 1)
				imdf1d->dim = Iterator_modifier1D::DIM1;
			else if (dim == 2)
				imdf1d->dim = Iterator_modifier1D::DIM2;
			else
				verror("Virtual track %s: invalid dimension projection of iterator modifier", vtrack.c_str());
		}

		enum { SSHIFT, ESHIFT, NUM_SHIFTS };
		static const char *shift_col_names[NUM_SHIFTS] = { "sshift", "eshift" };

		for (int i = 0; i < NUM_SHIFTS; i++) {
			SEXP rshift = get_rvector_col(rimdf, shift_col_names[i], vname.c_str(), false);

			if (!is_num_vector(rshift) || Rf_length(rshift) != 1 || !std::isfinite(num_elt(rshift, 0)))
				verror("Virtual track %s: %s must be an integer", vtrack.c_str(), shift_col_names[i]);

			int64_t shift = (int64_t)num_elt(rshift, 0);

			if (i == SSHIFT)
				imdf1d->sshift = shift;
			else if (i == ESHIFT)
				imdf1d->eshift = shift;
		}
	} else if (type == "2d") {
		if (!imdf2d)
			verror("Virtual track %s: 2D iterator modifier cannot be used with source that supports only 1D iterators", vtrack.c_str());

		enum { SSHIFT1, ESHIFT1, SSHIFT2, ESHIFT2, NUM_SHIFTS };
		static const char *shift_col_names[NUM_SHIFTS] = { "sshift1", "eshift1", "sshift2", "eshift2" };

		for (int i = 0; i < NUM_SHIFTS; i++) {
			SEXP rshift = get_rvector_col(rimdf, shift_col_names[i], vname.c_str(), false);

			if (!is_num_vector(rshift) || Rf_length(rshift) != 1 || !std::isfinite(num_elt(rshift, 0)))
				verror("Virtual track %s: %s must be an integer", vtrack.c_str(), shift_col_names[i]);

			int64_t shift = (int64_t)num_elt(rshift, 0);

			if (i == SSHIFT1)
				imdf2d->sshift1 = shift;
			else if (i == ESHIFT1)
				imdf2d->eshift1 = shift;
			else if (i == SSHIFT2)
				imdf2d->sshift2 = shift;
			else if (i == ESHIFT2)
				imdf2d->eshift2 = shift;
		}
	} else
		verror("Virtual track %s: invalid type of iterator modifier", vtrack.c_str());
}

TrackExpressionVars::Iterator_modifier1D *TrackExpressionVars::add_imdf(const Iterator_modifier1D &imdf)
{
	if (imdf == Iterator_modifier1D())
		return NULL;

	for (Iterator_modifiers1D::iterator iimdf = m_imdfs1d.begin(); iimdf != m_imdfs1d.end(); ++iimdf) {
		if (*iimdf == imdf)
			return &*iimdf;
	}

	if (m_imdfs1d.size() == m_imdfs1d.capacity())
		verror("Reached the limit of maximal number of tracks");

	m_imdfs1d.push_back(imdf);
	return &m_imdfs1d.back();
}

TrackExpressionVars::Iterator_modifier2D *TrackExpressionVars::add_imdf(const Iterator_modifier2D &imdf)
{
	if (imdf == Iterator_modifier2D())
		return NULL;

	for (Iterator_modifiers2D::iterator iimdf = m_imdfs2d.begin(); iimdf != m_imdfs2d.end(); ++iimdf) {
		if (*iimdf == imdf)
			return &*iimdf;
	}

	if (m_imdfs2d.size() == m_imdfs2d.capacity())
		verror("Reached the limit of maximal number of tracks");

	m_imdfs2d.push_back(imdf);
	return &m_imdfs2d.back();
}

TrackExpressionVars::Track_n_imdf &TrackExpressionVars::add_track_n_imdf(const string &track, GenomeTrack::Type track_type,
																		 const vector<unsigned> &slice, GenomeTrackArrays::SliceFunctions slice_func, double slice_percentile,
																		 const Iterator_modifier1D &imdf1d, const Iterator_modifier2D &imdf2d)
{
	Iterator_modifier1D *pimdf1d = add_imdf(imdf1d);
	Iterator_modifier2D *pimdf2d = add_imdf(imdf2d);

	for (Track_n_imdfs::iterator itrack_n_imdf = m_track_n_imdfs.begin(); itrack_n_imdf != m_track_n_imdfs.end(); ++itrack_n_imdf)
	{
		if (itrack_n_imdf->name == track &&
			itrack_n_imdf->slice == slice && itrack_n_imdf->slice_func == slice_func && itrack_n_imdf->slice_percentile == slice_percentile &&
			itrack_n_imdf->imdf1d == pimdf1d && itrack_n_imdf->imdf2d == pimdf2d)
			return *itrack_n_imdf;
	}

	if (m_track_n_imdfs.size() == m_track_n_imdfs.capacity())
		verror("Reached the limit of maximal number of tracks");

	m_track_n_imdfs.push_back(Track_n_imdf());
	Track_n_imdf &track_n_imdf = m_track_n_imdfs.back();
	track_n_imdf.name = track;
	track_n_imdf.track.reset();
	track_n_imdf.type = track_type;
	track_n_imdf.slice = slice;
	track_n_imdf.slice_func = slice_func;
	track_n_imdf.slice_percentile = slice_percentile;
	track_n_imdf.imdf1d = pimdf1d;
	track_n_imdf.imdf2d = pimdf2d;
	return track_n_imdf;
}

// Template implementation for attaching filter to any variable type with a 'filter' member
// Works with Track_var, Interv_var, and Value_var which all have:
//   std::shared_ptr<Genome1DFilter> filter
template<typename VarType>
void TrackExpressionVars::attach_filter_to_var(SEXP rvtrack, const string &vtrack, VarType &var)
{
	// Check for filter field in rvtrack
	SEXP rfilter = get_rvector_col(rvtrack, "filter", vtrack.c_str(), false);

	if (Rf_isNull(rfilter) || !Rf_isString(rfilter) || Rf_length(rfilter) != 1) {
		var.filter = nullptr;
		return;
	}

	// Get filter key
	const char *filter_key = CHAR(STRING_ELT(rfilter, 0));

	// Look up filter in registry
	var.filter = FilterRegistry::instance().get(filter_key);

	if (var.filter == nullptr) {
		verror("Virtual track %s: filter with key '%s' not found in registry", vtrack.c_str(), filter_key);
	}
}

// Explicit template instantiations for the three variable types
template void TrackExpressionVars::attach_filter_to_var<TrackExpressionVars::Track_var>(SEXP, const string &, Track_var &);
template void TrackExpressionVars::attach_filter_to_var<TrackExpressionVars::Interv_var>(SEXP, const string &, Interv_var &);
template void TrackExpressionVars::attach_filter_to_var<TrackExpressionVars::Value_var>(SEXP, const string &, Value_var &);
template void TrackExpressionVars::attach_filter_to_var<TrackExpressionVars::Function_var>(SEXP, const string &, Function_var &);

void TrackExpressionVars::add_vtrack_var(const string &vtrack, SEXP rvtrack)
{
	// Check for existing track vars
	for (Track_vars::const_iterator ivar = m_track_vars.begin(); ivar != m_track_vars.end(); ++ivar)
	{
		if (ivar->var_name == vtrack)
			return;
	}

	// Check for existing interval vars
	for (Interv_vars::const_iterator ivar = m_interv_vars.begin(); ivar != m_interv_vars.end(); ++ivar)
	{
		if (ivar->var_name == vtrack)
			return;
	}

	// Check for existing value vars
	for (Value_vars::const_iterator ivar = m_value_vars.begin(); ivar != m_value_vars.end(); ++ivar)
	{
		if (ivar->var_name == vtrack)
			return;
	}

	for (const Function_var &var : m_function_vars) {
		if (var.var_name == vtrack)
			return;
	}

	// A function of the iterator intervals as the source
	if (Rf_isFunction(get_rvector_col(rvtrack, "src", vtrack.c_str(), false))) {
		Iterator_modifier1D imdf1d;
		parse_imdf(rvtrack, vtrack, &imdf1d, NULL);
		if (imdf1d.dim != Iterator_modifier1D::DIM_NONE)
			verror("Virtual track %s: dim cannot be used with a function source", vtrack.c_str());
		m_function_vars.push_back(Function_var());
		Function_var &var = m_function_vars.back();
		var.var_name = vtrack;
		var.sshift = imdf1d.sshift;
		var.eshift = imdf1d.eshift;
		attach_filter_to_var(rvtrack, vtrack, var);
		// a table by iterator row needs this query's literal edits, as for a sequence virtual track
		SEXP rby = get_rvector_col(rvtrack, "edits.by", vtrack.c_str(), false);
		if (Rf_isString(rby) && Rf_length(rby) == 1 && !strcmp(CHAR(STRING_ELT(rby, 0)), "row"))
			var.row_edits = vtrack_row_edits(vtrack);
		return;
	}

	// First check if this is a PWM function
	SEXP rfunc = get_rvector_col(rvtrack, "func", vtrack.c_str(), false);
    if (!Rf_isNull(rfunc) && Rf_isString(rfunc)) {
        string func = CHAR(STRING_ELT(rfunc, 0));
        transform(func.begin(), func.end(), func.begin(), ::tolower);
        
        if (func == "pwm" || func == "pwm.max" || func == "pwm.max.pos" || func == "pwm.count") {
            // Create the Track_var without a Track_n_imdf
            m_track_vars.push_back(Track_var());
            Track_var &var = m_track_vars.back();
            var.var_name = vtrack;
            var.val_func = (func == "pwm" ? Track_var::PWM :
                           func == "pwm.max" ? Track_var::PWM_MAX :
                           func == "pwm.max.pos" ? Track_var::PWM_MAX_POS :
                           Track_var::PWM_COUNT);
            var.track_n_imdf = nullptr;  // No track needed for PWM
            var.seq_imdf1d = nullptr;
            
            SEXP rparams = get_rvector_col(rvtrack, "params", vtrack.c_str(), false);

			// Parse PWM parameters using helper struct
			TrackExprParams::PWMParams pwm_params = TrackExprParams::PWMParams::parse(rparams, vtrack);

			// Construct scorer with shared sequence fetcher for caching
			var.pwm_scorer = std::make_unique<PWMScorer>(
				pwm_params.core.pssm,
				vtrack_seqfetch(var, rvtrack, vtrack),
				pwm_params.extend_flag,
				func == "pwm" ? PWMScorer::TOTAL_LIKELIHOOD :
				func == "pwm.max" ? PWMScorer::MAX_LIKELIHOOD :
				func == "pwm.max.pos" ? PWMScorer::MAX_LIKELIHOOD_POS :
				PWMScorer::MOTIF_COUNT,
				static_cast<char>(pwm_params.core.strand_mode),
				pwm_params.core.spat_factor,
				pwm_params.core.spat_bin_size,
				static_cast<float>(pwm_params.core.score_thresh)
			);

            // Parse optional iterator modifier (sshift/eshift) for sequence-based vtracks
            Iterator_modifier1D imdf1d;
            parse_imdf(rvtrack, vtrack, &imdf1d, NULL);
            var.seq_imdf1d = add_imdf(imdf1d);

            var.percentile = numeric_limits<double>::quiet_NaN();
            var.requires_pv = false;

            // Attach filter if present
            attach_filter_to_var(rvtrack, vtrack, var);
            return;
        } else if (func == "kmer.count" || func == "kmer.frac")	{
			// Create the Track_var without a Track_n_imdf
			m_track_vars.push_back(Track_var());
			Track_var &var = m_track_vars.back();
			var.var_name = vtrack;
			var.val_func = func == "kmer.count" ? Track_var::KMER_COUNT : Track_var::KMER_FRAC;
			var.track_n_imdf = nullptr; // No track needed for kmer
            var.seq_imdf1d = nullptr;
			var.percentile = numeric_limits<double>::quiet_NaN();
			SEXP rparams = get_rvector_col(rvtrack, "params", vtrack.c_str(), false);

			// Parse KMER parameters using helper struct
			TrackExprParams::KmerParams kmer_params = TrackExprParams::KmerParams::parse(rparams, vtrack);

			KmerCounter::CountMode mode = func == "kmer.count" ? KmerCounter::SUM : KmerCounter::FRACTION;
			var.kmer_counter = std::make_unique<KmerCounter>(kmer_params.kmer.c_str(), vtrack_seqfetch(var, rvtrack, vtrack), mode,
			                                                   kmer_params.extend, kmer_params.strand);

            // Parse optional iterator modifier (sshift/eshift) for sequence-based vtracks
            Iterator_modifier1D imdf1d;
            parse_imdf(rvtrack, vtrack, &imdf1d, NULL);
            var.seq_imdf1d = add_imdf(imdf1d);

            var.requires_pv = false;

            // Attach filter if present
            attach_filter_to_var(rvtrack, vtrack, var);
			return;
		} else if (func == "masked.count" || func == "masked.frac") {
			// Create the Track_var without a Track_n_imdf
			m_track_vars.push_back(Track_var());
			Track_var &var = m_track_vars.back();
			var.var_name = vtrack;
			var.val_func = func == "masked.count" ? Track_var::MASKED_COUNT : Track_var::MASKED_FRAC;
			var.track_n_imdf = nullptr; // No track needed for masked counting
			var.seq_imdf1d = nullptr;
			var.percentile = numeric_limits<double>::quiet_NaN();

			// No parameters needed for masked counting (unlike PWM/KMER)
			// Just create the counter with the appropriate mode
			MaskedBpCounter::CountMode mode =
				func == "masked.count" ? MaskedBpCounter::COUNT : MaskedBpCounter::FRACTION;
			var.masked_counter = std::make_unique<MaskedBpCounter>(vtrack_seqfetch(var, rvtrack, vtrack), mode);

			// Parse optional iterator modifier (sshift/eshift) for sequence-based vtracks
			Iterator_modifier1D imdf1d;
			parse_imdf(rvtrack, vtrack, &imdf1d, NULL);
			var.seq_imdf1d = add_imdf(imdf1d);

			var.requires_pv = false;

			// Attach filter if present
			attach_filter_to_var(rvtrack, vtrack, var);
			return;
		} else if (func == "pwm.edit_distance" ||
		           func == "pwm.edit_distance.pos" ||
		           func == "pwm.max.edit_distance") {
            // Create the Track_var without a Track_n_imdf
            m_track_vars.push_back(Track_var());
            Track_var &var = m_track_vars.back();
            var.var_name = vtrack;
            if (func == "pwm.edit_distance") {
                var.val_func = Track_var::PWM_EDIT_DISTANCE;
            } else if (func == "pwm.edit_distance.pos") {
                var.val_func = Track_var::PWM_EDIT_DISTANCE_POS;
            } else {
                var.val_func = Track_var::PWM_MAX_EDIT_DISTANCE;
            }
            var.track_n_imdf = nullptr;  // No track needed for PWM edit distance
            var.seq_imdf1d = nullptr;

            SEXP rparams = get_rvector_col(rvtrack, "params", vtrack.c_str(), false);

            // Parse PWM parameters using helper struct
            TrackExprParams::PWMParams pwm_params = TrackExprParams::PWMParams::parse(rparams, vtrack);

            // Extract max_edits parameter (optional, default -1 for exact computation)
            int max_edits = -1;
            if (Rf_isNewList(rparams)) {
                int me_idx = findListElementIndex(rparams, "max_edits");
                if (me_idx >= 0) {
                    SEXP rmax_edits = VECTOR_ELT(rparams, me_idx);
                    if (!Rf_isNull(rmax_edits)) {
                        if (Rf_isInteger(rmax_edits)) {
                            max_edits = INTEGER(rmax_edits)[0];
                        } else if (Rf_isReal(rmax_edits)) {
                            max_edits = static_cast<int>(REAL(rmax_edits)[0]);
                        } else {
                            verror("max_edits parameter must be NULL or a positive integer for vtrack %s", vtrack.c_str());
                        }
                        if (max_edits < 1) {
                            verror("max_edits must be a positive integer or NULL for vtrack %s", vtrack.c_str());
                        }
                    }
                }
            }

            // Extract max_indels parameter (optional, default 0 = substitutions only)
            int max_indels = 0;
            if (Rf_isNewList(rparams)) {
                int mi_idx = findListElementIndex(rparams, "max_indels");
                if (mi_idx >= 0) {
                    SEXP rmax_indels = VECTOR_ELT(rparams, mi_idx);
                    if (!Rf_isNull(rmax_indels)) {
                        if (Rf_isInteger(rmax_indels)) {
                            max_indels = INTEGER(rmax_indels)[0];
                        } else if (Rf_isReal(rmax_indels)) {
                            max_indels = static_cast<int>(REAL(rmax_indels)[0]);
                        } else {
                            verror("max_indels parameter must be NULL or a non-negative integer for vtrack %s", vtrack.c_str());
                        }
                        if (max_indels < 0) {
                            verror("max_indels must be a non-negative integer or NULL for vtrack %s", vtrack.c_str());
                        }
                    }
                }
            }

            // Extract score.min parameter (optional, default NaN = no filter)
            float score_min = std::numeric_limits<float>::quiet_NaN();
            if (Rf_isNewList(rparams)) {
                int sm_idx = findListElementIndex(rparams, "score.min");
                if (sm_idx >= 0) {
                    SEXP rscore_min = VECTOR_ELT(rparams, sm_idx);
                    if (!Rf_isNull(rscore_min)) {
                        if (Rf_isReal(rscore_min) && Rf_length(rscore_min) == 1) {
                            score_min = static_cast<float>(REAL(rscore_min)[0]);
                        } else if (Rf_isInteger(rscore_min) && Rf_length(rscore_min) == 1) {
                            score_min = static_cast<float>(INTEGER(rscore_min)[0]);
                        } else {
                            verror("score.min parameter must be NULL or a single numeric value for vtrack %s", vtrack.c_str());
                        }
                    }
                }
            }

            // Extract score.max parameter (optional, default NaN = no filter)
            float score_max = std::numeric_limits<float>::quiet_NaN();
            if (Rf_isNewList(rparams)) {
                int smx_idx = findListElementIndex(rparams, "score.max");
                if (smx_idx >= 0) {
                    SEXP rscore_max = VECTOR_ELT(rparams, smx_idx);
                    if (!Rf_isNull(rscore_max)) {
                        if (Rf_isReal(rscore_max) && Rf_length(rscore_max) == 1) {
                            score_max = static_cast<float>(REAL(rscore_max)[0]);
                        } else if (Rf_isInteger(rscore_max) && Rf_length(rscore_max) == 1) {
                            score_max = static_cast<float>(INTEGER(rscore_max)[0]);
                        } else {
                            verror("score.max parameter must be NULL or a single numeric value for vtrack %s", vtrack.c_str());
                        }
                    }
                }
            }

            auto direction = parse_direction_param(rparams, vtrack);

            PWMEditDistanceScorer::Mode mode = PWMEditDistanceScorer::Mode::MIN_EDITS;
            if (var.val_func == Track_var::PWM_EDIT_DISTANCE_POS) {
                mode = PWMEditDistanceScorer::Mode::MIN_EDITS_POSITION;
            } else if (var.val_func == Track_var::PWM_MAX_EDIT_DISTANCE) {
                mode = PWMEditDistanceScorer::Mode::PWM_MAX_EDITS;
            }

            // Construct scorer with shared sequence fetcher for caching
            var.pwm_edit_distance_scorer = std::make_unique<PWMEditDistanceScorer>(
                pwm_params.core.pssm,
                vtrack_seqfetch(var, rvtrack, vtrack),
                static_cast<float>(pwm_params.core.score_thresh),
                max_edits,
                pwm_params.extend_flag,
                static_cast<char>(pwm_params.core.strand_mode),
                mode,
                score_min,
                max_indels,
                score_max,
                direction
            );

            // Parse optional iterator modifier (sshift/eshift) for sequence-based vtracks
            Iterator_modifier1D imdf1d;
            parse_imdf(rvtrack, vtrack, &imdf1d, NULL);
            var.seq_imdf1d = add_imdf(imdf1d);

            var.percentile = numeric_limits<double>::quiet_NaN();
            var.requires_pv = false;

            // Attach filter if present
            attach_filter_to_var(rvtrack, vtrack, var);
            return;
        } else if (func == "pwm.edit_distance.lse" ||
                   func == "pwm.edit_distance.lse.pos") {
            // LSE-mode edit distance: minimum edits to raise LSE score above threshold
            m_track_vars.push_back(Track_var());
            Track_var &var = m_track_vars.back();
            var.var_name = vtrack;
            if (func == "pwm.edit_distance.lse") {
                var.val_func = Track_var::PWM_EDIT_DISTANCE_LSE;
            } else {
                var.val_func = Track_var::PWM_EDIT_DISTANCE_LSE_POS;
            }
            var.track_n_imdf = nullptr;
            var.seq_imdf1d = nullptr;

            SEXP rparams = get_rvector_col(rvtrack, "params", vtrack.c_str(), false);

            // Parse PWM parameters using helper struct
            TrackExprParams::PWMParams pwm_params = TrackExprParams::PWMParams::parse(rparams, vtrack);

            // Extract max_edits parameter (optional, default -1 for unlimited)
            int max_edits = -1;
            if (Rf_isNewList(rparams)) {
                int me_idx = findListElementIndex(rparams, "max_edits");
                if (me_idx >= 0) {
                    SEXP rmax_edits = VECTOR_ELT(rparams, me_idx);
                    if (!Rf_isNull(rmax_edits)) {
                        if (Rf_isInteger(rmax_edits)) {
                            max_edits = INTEGER(rmax_edits)[0];
                        } else if (Rf_isReal(rmax_edits)) {
                            max_edits = static_cast<int>(REAL(rmax_edits)[0]);
                        } else {
                            verror("max_edits parameter must be NULL or a positive integer for vtrack %s", vtrack.c_str());
                        }
                        if (max_edits < 1) {
                            verror("max_edits must be a positive integer or NULL for vtrack %s", vtrack.c_str());
                        }
                    }
                }
            }

            // Extract score.min parameter (optional, default NaN = no filter)
            float score_min = std::numeric_limits<float>::quiet_NaN();
            if (Rf_isNewList(rparams)) {
                int sm_idx = findListElementIndex(rparams, "score.min");
                if (sm_idx >= 0) {
                    SEXP rscore_min = VECTOR_ELT(rparams, sm_idx);
                    if (!Rf_isNull(rscore_min)) {
                        if (Rf_isReal(rscore_min) && Rf_length(rscore_min) == 1) {
                            score_min = static_cast<float>(REAL(rscore_min)[0]);
                        } else if (Rf_isInteger(rscore_min) && Rf_length(rscore_min) == 1) {
                            score_min = static_cast<float>(INTEGER(rscore_min)[0]);
                        } else {
                            verror("score.min parameter must be NULL or a single numeric value for vtrack %s", vtrack.c_str());
                        }
                    }
                }
            }

            // Extract score.max parameter (optional, default NaN = no filter)
            float score_max = std::numeric_limits<float>::quiet_NaN();
            if (Rf_isNewList(rparams)) {
                int smx_idx = findListElementIndex(rparams, "score.max");
                if (smx_idx >= 0) {
                    SEXP rscore_max = VECTOR_ELT(rparams, smx_idx);
                    if (!Rf_isNull(rscore_max)) {
                        if (Rf_isReal(rscore_max) && Rf_length(rscore_max) == 1) {
                            score_max = static_cast<float>(REAL(rscore_max)[0]);
                        } else if (Rf_isInteger(rscore_max) && Rf_length(rscore_max) == 1) {
                            score_max = static_cast<float>(INTEGER(rscore_max)[0]);
                        } else {
                            verror("score.max parameter must be NULL or a single numeric value for vtrack %s", vtrack.c_str());
                        }
                    }
                }
            }

            PWMLseEditDistanceScorer::Mode lse_mode = PWMLseEditDistanceScorer::Mode::LSE_EDIT_DISTANCE;
            if (var.val_func == Track_var::PWM_EDIT_DISTANCE_LSE_POS) {
                lse_mode = PWMLseEditDistanceScorer::Mode::LSE_EDIT_DISTANCE_POS;
            }

            auto lse_direction = parse_direction_param(rparams, vtrack);

            // Construct LSE scorer with shared sequence fetcher
            var.pwm_lse_edit_distance_scorer = std::make_unique<PWMLseEditDistanceScorer>(
                pwm_params.core.pssm,
                vtrack_seqfetch(var, rvtrack, vtrack),
                static_cast<float>(pwm_params.core.score_thresh),
                max_edits,
                pwm_params.extend_flag,
                static_cast<char>(pwm_params.core.strand_mode),
                lse_mode,
                score_min,
                score_max,
                lse_direction
            );

            // Parse optional iterator modifier
            Iterator_modifier1D imdf1d;
            parse_imdf(rvtrack, vtrack, &imdf1d, NULL);
            var.seq_imdf1d = add_imdf(imdf1d);

            var.percentile = numeric_limits<double>::quiet_NaN();
            var.requires_pv = false;

            // Attach filter if present
            attach_filter_to_var(rvtrack, vtrack, var);
            return;
        } else if (func == "pwm.n_mutations") {
            // N_MUTATIONS mode: count single-base substitutions that independently cross threshold
            m_track_vars.push_back(Track_var());
            Track_var &var = m_track_vars.back();
            var.var_name = vtrack;
            var.val_func = Track_var::PWM_N_MUTATIONS;
            var.track_n_imdf = nullptr;
            var.seq_imdf1d = nullptr;

            SEXP rparams = get_rvector_col(rvtrack, "params", vtrack.c_str(), false);

            // Parse PWM parameters using helper struct
            TrackExprParams::PWMParams pwm_params = TrackExprParams::PWMParams::parse(rparams, vtrack);

            // Extract score.min parameter (optional, default NaN = no filter)
            float score_min = std::numeric_limits<float>::quiet_NaN();
            if (Rf_isNewList(rparams)) {
                int sm_idx = findListElementIndex(rparams, "score.min");
                if (sm_idx >= 0) {
                    SEXP rscore_min = VECTOR_ELT(rparams, sm_idx);
                    if (!Rf_isNull(rscore_min)) {
                        if (Rf_isReal(rscore_min) && Rf_length(rscore_min) == 1) {
                            score_min = static_cast<float>(REAL(rscore_min)[0]);
                        } else if (Rf_isInteger(rscore_min) && Rf_length(rscore_min) == 1) {
                            score_min = static_cast<float>(INTEGER(rscore_min)[0]);
                        } else {
                            verror("score.min parameter must be NULL or a single numeric value for vtrack %s", vtrack.c_str());
                        }
                    }
                }
            }

            // Extract score.max parameter (optional, default NaN = no filter)
            float score_max = std::numeric_limits<float>::quiet_NaN();
            if (Rf_isNewList(rparams)) {
                int smx_idx = findListElementIndex(rparams, "score.max");
                if (smx_idx >= 0) {
                    SEXP rscore_max = VECTOR_ELT(rparams, smx_idx);
                    if (!Rf_isNull(rscore_max)) {
                        if (Rf_isReal(rscore_max) && Rf_length(rscore_max) == 1) {
                            score_max = static_cast<float>(REAL(rscore_max)[0]);
                        } else if (Rf_isInteger(rscore_max) && Rf_length(rscore_max) == 1) {
                            score_max = static_cast<float>(INTEGER(rscore_max)[0]);
                        } else {
                            verror("score.max parameter must be NULL or a single numeric value for vtrack %s", vtrack.c_str());
                        }
                    }
                }
            }

            auto direction = parse_direction_param(rparams, vtrack);

            // Construct scorer with N_MUTATIONS mode, no max_edits or max_indels
            var.pwm_edit_distance_scorer = std::make_unique<PWMEditDistanceScorer>(
                pwm_params.core.pssm,
                vtrack_seqfetch(var, rvtrack, vtrack),
                static_cast<float>(pwm_params.core.score_thresh),
                -1,  // max_edits: not applicable for n_mutations
                pwm_params.extend_flag,
                static_cast<char>(pwm_params.core.strand_mode),
                PWMEditDistanceScorer::Mode::N_MUTATIONS,
                score_min,
                0,   // max_indels: not applicable for n_mutations
                score_max,
                direction
            );

            // Parse optional iterator modifier
            Iterator_modifier1D imdf1d;
            parse_imdf(rvtrack, vtrack, &imdf1d, NULL);
            var.seq_imdf1d = add_imdf(imdf1d);

            var.percentile = numeric_limits<double>::quiet_NaN();
            var.requires_pv = false;

            // Attach filter if present
            attach_filter_to_var(rvtrack, vtrack, var);
            return;
        } else if (func == "potts" || func == "potts.max" ||
                   func == "potts.max.pos" || func == "potts.count") {
            // Create the Track_var without a Track_n_imdf
            m_track_vars.push_back(Track_var());
            Track_var &var = m_track_vars.back();
            var.var_name = vtrack;
            var.val_func = (func == "potts" ? Track_var::POTTS :
                            func == "potts.max" ? Track_var::POTTS_MAX :
                            func == "potts.max.pos" ? Track_var::POTTS_MAX_POS :
                            Track_var::POTTS_COUNT);
            // Load-bearing, not cosmetic: register_track_functions() and the
            // iterator checks in init() dereference track_n_imdf and are only
            // safe here because they filter sequence-based funcs out first.
            var.track_n_imdf = nullptr;  // No track needed for potts
            var.seq_imdf1d = nullptr;

            SEXP rparams = get_rvector_col(rvtrack, "params", vtrack.c_str(), false);

            // The same parser C_gseq_potts uses, so a potts vtrack and
            // gseq.potts cannot disagree about what a model means.
            PottsParams potts_params = PottsParams::parse(rparams, vtrack);

            // Construct scorer with shared sequence fetcher for caching
            var.potts_scorer = std::make_unique<PottsScorer>(
                potts_params.model,
                vtrack_seqfetch(var, rvtrack, vtrack),
                potts_params.extend_flag,
                func == "potts" ? PottsScorer::TOTAL_LIKELIHOOD :
                func == "potts.max" ? PottsScorer::MAX_LIKELIHOOD :
                func == "potts.max.pos" ? PottsScorer::MAX_LIKELIHOOD_POS :
                PottsScorer::MOTIF_COUNT,
                potts_params.bidirect,
                potts_params.strand_mode,
                potts_params.score_thresh,
                potts_params.max_edits
            );

            // Parse optional iterator modifier (sshift/eshift) for sequence-based vtracks
            Iterator_modifier1D imdf1d;
            parse_imdf(rvtrack, vtrack, &imdf1d, NULL);
            var.seq_imdf1d = add_imdf(imdf1d);

            var.percentile = numeric_limits<double>::quiet_NaN();
            var.requires_pv = false;

            // Attach filter if present
            attach_filter_to_var(rvtrack, vtrack, var);
            return;
        }
	}

	if (!Rf_isNull(get_rvector_col(rvtrack, "edits", vtrack.c_str(), false)))
		verror("Virtual track %s: edits apply only to a virtual track that reads sequence "
			   "(src = NULL with a pwm, kmer, masked or potts function)", vtrack.c_str());

	// Only check source if not a sequence-based function
	SEXP rsrc = get_rvector_col(rvtrack, "src", vtrack.c_str(), false);
	if (Rf_isNull(rsrc))
	{
		verror("Source must be specified for non-sequence-based virtual tracks");
	}

    if (Rf_isString(rsrc) && Rf_length(rsrc) == 1)
    {
        string track(CHAR(STRING_ELT(rsrc, 0)));

        if (TrackNameIndex::gtracks(find_in_misha(m_iu.get_env(), "GTRACKS"))->find(track))
        {
            add_vtrack_var_src_track(rvtrack, vtrack, track);
            return;
        }
    }

	// Check if rsrc is a data.frame with interval columns and value column (value-based vtrack)
	if (TYPEOF(rsrc) == VECSXP) {  // data.frame is a VECSXP (list)
		SEXP names = Rf_getAttrib(rsrc, R_NamesSymbol);
		if (names != R_NilValue && TYPEOF(names) == STRSXP) {
			// Check if it has chrom, start, end columns
			bool has_chrom = false, has_start = false, has_end = false;
			int value_idx = -1;

			for (int i = 0; i < Rf_length(names); i++) {
				const char *name = CHAR(STRING_ELT(names, i));
				if (!strcmp(name, "chrom")) { has_chrom = true; }
				else if (!strcmp(name, "start")) { has_start = true; }
				else if (!strcmp(name, "end")) { has_end = true; }
				// Look for numeric columns (not chrom/start/end/strand) as value columns
				else if (strcmp(name, "strand") != 0 && strcmp(name, "intervalID") != 0) {
					SEXP col = VECTOR_ELT(rsrc, i);
					// (a factor is stored as the integer codes of its levels)
					if ((TYPEOF(col) == REALSXP || TYPEOF(col) == INTSXP) && !Rf_isFactor(col)) {
						if (value_idx == -1) {  // Take first numeric column as value
							value_idx = i;
						}
					}
				}
			}

			// Check what function is requested
			SEXP rfunc = get_rvector_col(rvtrack, "func", vtrack.c_str(), false);
			string func;
			if (Rf_isNull(rfunc))
				func = Value_var::FUNC_NAMES[Value_var::AVG];
			else {
				func = CHAR(STRING_ELT(rfunc, 0));
				transform(func.begin(), func.end(), func.begin(), ::tolower);
			}

			// Check if this is an interval-based function (distance, distance.center, distance.edge, coverage, neighbor.count)
			bool is_interval_func = (!strcmp(func.c_str(), "distance") ||
			                         !strcmp(func.c_str(), "distance.center") ||
			                         !strcmp(func.c_str(), "distance.edge") ||
			                         !strcmp(func.c_str(), "coverage") ||
			                         !strcmp(func.c_str(), "neighbor.count"));

			// If we have interval columns AND a value column AND it's NOT an interval function,
			// treat as value-based vtrack
			if (has_chrom && has_start && has_end && value_idx >= 0 && !is_interval_func) {
				GIntervals intervs;
				vector<float> vals;

				// Convert to intervals and extract values
				m_iu.convert_rintervs(rsrc, &intervs, NULL);

				// Extract values
				SEXP value_col = VECTOR_ELT(rsrc, value_idx);
				int n = Rf_length(value_col);
				vals.reserve(n);

				if (TYPEOF(value_col) == REALSXP) {
					for (int i = 0; i < n; i++) {
						vals.push_back(static_cast<float>(REAL(value_col)[i]));
					}
				} else if (TYPEOF(value_col) == INTSXP) {
					for (int i = 0; i < n; i++) {
						int ival = INTEGER(value_col)[i];
						if (ival == NA_INTEGER)
							vals.push_back(numeric_limits<float>::quiet_NaN());
						else
							vals.push_back(static_cast<float>(ival));
					}
				}

				add_vtrack_var_src_value(rvtrack, vtrack, intervs, vals);
				return;
			}
		}
	}

	GIntervals intervs1d;
	GIntervals2D intervs2d;

	try
	{
		m_iu.convert_rintervs(rsrc, &intervs1d, &intervs2d);
	} catch (TGLException &e) {
		// (the message of a source given by its name ends with the hint of convert_rintervs() already)
		verror("Source of virtual track %s was not recognized neither as a track nor as intervals. (\"%s\")", vtrack.c_str(), e.msg());
	}
	add_vtrack_var_src_interv(rvtrack, vtrack, intervs1d, intervs2d);
}

TrackExpressionVars::Track_var &TrackExpressionVars::add_track_var(const string &track)
{
	for (Track_vars::iterator ivar = m_track_vars.begin(); ivar != m_track_vars.end(); ++ivar) {
		if (ivar->var_name == track)
			return *ivar;
	}

	GenomeTrack::Type track_type = GenomeTrack::get_type(m_iu.get_chrom_files(track2path(m_iu.get_env(), track)));
	Track_n_imdf &track_n_imdf = add_track_n_imdf(track, track_type, vector<unsigned>(), GenomeTrackArrays::S_AVG, 0, Iterator_modifier1D(), Iterator_modifier2D());

	m_track_vars.push_back(Track_var());
	Track_var &var = m_track_vars.back();
	var.var_name = track;
	var.val_func = Track_var::REG;
	var.percentile = numeric_limits<double>::quiet_NaN();
	var.requires_pv = false;
	var.track_n_imdf = &track_n_imdf;
	return var;
}

TrackExpressionVars::Track_var &TrackExpressionVars::add_vtrack_var_src_track(SEXP rvtrack, const string &vtrack, const string &track)
{
	GenomeTrack::Type track_type = GenomeTrack::get_type(m_iu.get_chrom_files(track2path(m_iu.get_env(), track)));
	Iterator_modifier1D imdf1d;
	Iterator_modifier2D imdf2d;

	if (GenomeTrack::is_1d(track_type))
		parse_imdf(rvtrack, vtrack, &imdf1d, NULL);
	else
		parse_imdf(rvtrack, vtrack, NULL, &imdf2d);

	SEXP rslice = get_rvector_col(rvtrack, "slice", vtrack.c_str(), false);
	vector<unsigned> slice;
	GenomeTrackArrays::SliceFunctions slice_func = GenomeTrackArrays::S_AVG;
	double slice_percentile = 0;

	if (!Rf_isNull(rslice)) {
		if (track_type != GenomeTrack::ARRAYS)
			verror("Slices are not supported by %s tracks", GenomeTrack::TYPE_NAMES[track_type]);

		SEXP rslice_func = get_rvector_col(rslice, "func", vtrack.c_str(), false);

    	if (!Rf_isNull(rslice_func)) {
    		string slice_func_str;

    		if (track_type != GenomeTrack::ARRAYS)
    			verror("Slices are not supported by %s tracks", GenomeTrack::TYPE_NAMES[track_type]);

    		if (!Rf_isString(rslice_func))
    			verror("slice function argument must be a string");

    		SEXP rslice_params = get_rvector_col(rslice, "params", vtrack.c_str(), false);

    		slice_func_str = CHAR(STRING_ELT(rslice_func, 0));
    		transform(slice_func_str.begin(), slice_func_str.end(), slice_func_str.begin(), ::tolower);

    		int ifunc;
    		for (ifunc = 0; ifunc < GenomeTrackArrays::NUM_S_FUNCS; ++ifunc) {
    			if (!strcmp(slice_func_str.c_str(), GenomeTrackArrays::SLICE_FUNCTION_NAMES[ifunc])) {
    				slice_func = (GenomeTrackArrays::SliceFunctions)ifunc;
					if (slice_func == GenomeTrackArrays::S_QUANTILE) {
						if (Rf_isNull(rslice_params))
							verror("Virtual track %s: slice function %s requires an additional parameter (percentile) to be specified", vtrack.c_str(), slice_func_str.c_str());
						if (!Rf_isReal(rslice_params) || Rf_length(rslice_params) != 1)
							verror("Virtual track %s: invalid parameters used for function %s", vtrack.c_str(), slice_func_str.c_str());
						slice_percentile = REAL(rslice_params)[0];
						if (slice_percentile < 0 || slice_percentile > 1)
							verror("Virtual track %s: parameter (percentile) used for function %s is out of range", vtrack.c_str(), slice_func_str.c_str());
					} else if (!Rf_isNull(rslice_params))
    					verror("Virtual track %s: slice function %s does not accept any parameters", vtrack.c_str(), slice_func_str.c_str());
    				break;
    			}
    		}

    		if (ifunc >= GenomeTrackArrays::NUM_S_FUNCS)
    			verror("Virtual track %s: invalid function %s used with a track", vtrack.c_str(), slice_func_str.c_str());
    	}

		SEXP rslice_idx = get_rvector_col(rslice, "slice", vtrack.c_str(), false);
		if (!Rf_isNull(rslice_idx)) {
			if (!Rf_isReal(rslice_idx) && !Rf_isInteger(rslice_idx)) 
				verror("Virtual track %s: invalid slice parameters", vtrack.c_str());

			for (int i = 0; i < Rf_length(rslice_idx); ++i) {
				double idx = Rf_isReal(rslice_idx) ? REAL(rslice_idx)[i] : INTEGER(rslice_idx)[i];
				if (idx < 1 || idx != (double)(int)idx)
					verror("Virtual track %s: slice indices must be positive integers", vtrack.c_str());
				slice.push_back((unsigned)(idx - 1));
			}

			sort(slice.begin(), slice.end());
			vector<unsigned>::iterator new_end = unique(slice.begin(), slice.end());
			slice.resize(new_end - slice.begin());
		}
	}

	Track_n_imdf &track_n_imdf = add_track_n_imdf(track, track_type, slice, slice_func, slice_percentile, imdf1d, imdf2d);

	m_track_vars.push_back(Track_var());
	Track_var &var = m_track_vars.back();
	var.var_name = vtrack;
	var.track_n_imdf = &track_n_imdf;

	SEXP rfunc = get_rvector_col(rvtrack, "func", vtrack.c_str(), false);
	SEXP rparams = get_rvector_col(rvtrack, "params", vtrack.c_str(), false);
	string func;

	if (Rf_isNull(rfunc))
		func = Track_var::FUNC_NAMES[Track_var::REG];
	else {
		if (!Rf_isString(rfunc))
			verror("Function argument must be a string");

		func = CHAR(STRING_ELT(rfunc, 0));
		transform(func.begin(), func.end(), func.begin(), ::tolower);
	}

	int ifunc;
	for (ifunc = 0; ifunc < Track_var::NUM_FUNCS; ++ifunc) {
		if (!strcmp(func.c_str(), Track_var::FUNC_NAMES[ifunc])) {
			if ((GenomeTrack::is_1d(track_type) && ifunc == Track_var::OCCUPIED_AREA) ||
					(GenomeTrack::is_2d(track_type) && (ifunc == Track_var::REG_NEAREST || ifunc == Track_var::STDDEV || ifunc == Track_var::SUM || ifunc == Track_var::LSE)) ||
					(track_type == GenomeTrack::COMPUTED && ifunc == Track_var::QUANTILE) ||
					(track_type != GenomeTrack::FIXED_BIN && (ifunc == Track_var::PV || ifunc == Track_var::PV_MIN || ifunc == Track_var::PV_MAX)))
				verror("Virtual track %s: function %s is not supported by %s tracks", vtrack.c_str(), func.c_str(), GenomeTrack::TYPE_NAMES[track_type]);
	
			if (ifunc == Track_var::QUANTILE) {
				if (Rf_isNull(rparams))
					verror("Virtual track %s: function %s requires an additional parameter (percentile) to be specified", vtrack.c_str(), func.c_str());
				if (!is_num_vector(rparams) || Rf_length(rparams) != 1)
					verror("Virtual track %s: invalid parameters used for function %s", vtrack.c_str(), func.c_str());
				var.percentile = num_elt(rparams, 0);
				if (!(var.percentile >= 0 && var.percentile <= 1))
					verror("Virtual track %s: parameter (percentile) used for function %s is out of range", vtrack.c_str(), func.c_str());
				
			} else	if (ifunc == Track_var::PWM || ifunc == Track_var::PWM_MAX || ifunc == Track_var::PWM_MAX_POS || ifunc == Track_var::PWM_COUNT) {
				var.percentile = numeric_limits<double>::quiet_NaN();

				TrackExprParams::PWMParams pwm_params = TrackExprParams::PWMParams::parse(rparams, vtrack);

				// Read extend parameter from vtrack (overrides default)
				SEXP rextend = get_rvector_col(rvtrack, "extend", vtrack.c_str(), false);
				bool extend = true; // default value (matching constructor default)
				if (!Rf_isNull(rextend)) {
					if (!is_true_or_false(rextend))
						verror("Virtual track %s: extend parameter must be TRUE or FALSE", vtrack.c_str());
					extend = LOGICAL(rextend)[0];
				}
				pwm_params.extend_flag = extend;
				pwm_params.core.extend = extend ? std::max(0, (int)pwm_params.core.pssm.size() - 1) : 0;

				var.pwm_scorer = std::make_unique<PWMScorer>(
					pwm_params.core.pssm,
					&m_shared_seqfetch,
					pwm_params.extend_flag,
					ifunc == Track_var::PWM ? PWMScorer::TOTAL_LIKELIHOOD :
					ifunc == Track_var::PWM_MAX ? PWMScorer::MAX_LIKELIHOOD :
					ifunc == Track_var::PWM_MAX_POS ? PWMScorer::MAX_LIKELIHOOD_POS :
					PWMScorer::MOTIF_COUNT,
					static_cast<char>(pwm_params.core.strand_mode),
					pwm_params.core.spat_factor,
					pwm_params.core.spat_bin_size,
					static_cast<float>(pwm_params.core.score_thresh));
			} else if(ifunc == Track_var::KMER_COUNT || ifunc == Track_var::KMER_FRAC) {
				if (Rf_isNull(rparams)){
					verror("Virtual track %s: function %s requires a parameter (kmer string)", vtrack.c_str(), func.c_str());
				}

				if (!Rf_isString(rparams) || Rf_length(rparams) != 1){
					verror("Virtual track %s: function %s requires a string parameter", vtrack.c_str(), func.c_str());
				}
				var.percentile = numeric_limits<double>::quiet_NaN();

				// Read extend parameter from vtrack
				SEXP rextend = get_rvector_col(rvtrack, "extend", vtrack.c_str(), false);
				bool extend = true; // default value (matching constructor default)
				if (!Rf_isNull(rextend)) {
					if (!is_true_or_false(rextend))
						verror("Virtual track %s: extend parameter must be TRUE or FALSE", vtrack.c_str());
					extend = LOGICAL(rextend)[0];
				}

				// Read strand parameter from vtrack
				SEXP rstrand = get_rvector_col(rvtrack, "strand", vtrack.c_str(), false);
				char strand = 0; // default value (both strands)
				if (!Rf_isNull(rstrand)) {
					if ((!Rf_isReal(rstrand) && !Rf_isInteger(rstrand)) || Rf_length(rstrand) != 1)
						verror("Virtual track %s: strand parameter must be numeric", vtrack.c_str());
					strand = (char)Rf_asReal(rstrand);
				}

				// Get the kmer string
				const char *kmer = CHAR(STRING_ELT(rparams, 0));
				KmerCounter::CountMode mode = ifunc == Track_var::KMER_COUNT ? KmerCounter::SUM : KmerCounter::FRACTION;

				var.kmer_counter = std::make_unique<KmerCounter>(kmer, &m_shared_seqfetch, mode, extend, strand);
				break;

			} else{
				var.percentile = numeric_limits<double>::quiet_NaN();
				if (!Rf_isNull(rparams))
					verror("Virtual track %s: function %s does not accept any parameters", vtrack.c_str(), func.c_str());
			}

			var.val_func = (Track_var::Val_func)ifunc;
			var.requires_pv = ifunc == Track_var::PV || ifunc == Track_var::PV_MIN || ifunc == Track_var::PV_MAX;
			break;
		}
	}

	if (ifunc >= Track_var::NUM_FUNCS)
        verror("Virtual track %s: invalid function %s used for a virtual track", vtrack.c_str(), func.c_str());

	// Attach filter if present
	// Check if filter is being applied to 2D track
	SEXP rfilter = get_rvector_col(rvtrack, "filter", vtrack.c_str(), false);
	if (!Rf_isNull(rfilter) && GenomeTrack::is_2d(track_type)) {
		verror("Virtual track %s: Filters are not yet supported for 2D tracks", vtrack.c_str());
	}

	attach_filter_to_var(rvtrack, vtrack, var);

	return var;
}

TrackExpressionVars::Interv_var &TrackExpressionVars::add_vtrack_var_src_interv(SEXP rvtrack, const string &vtrack, GIntervals &intervs1d, GIntervals2D &intervs2d)
{
	if (intervs1d.empty() && !intervs2d.empty())
		verror("Virtual track %s: virtual tracks do not support 2D intervals as a source", vtrack.c_str());

	m_interv_vars.push_back(Interv_var());
	Interv_var &var = m_interv_vars.back();

	var.var_name = vtrack;
	Iterator_modifier1D imdf1d;
	parse_imdf(rvtrack, vtrack, &imdf1d, NULL);
	var.imdf1d = add_imdf(imdf1d);

	SEXP rfunc = get_rvector_col(rvtrack, "func", vtrack.c_str(), false);
	SEXP rparams = get_rvector_col(rvtrack, "params", vtrack.c_str(), false);
	string func;

	if (Rf_isNull(rfunc))
		func = Interv_var::FUNC_NAMES[Interv_var::DIST];
	else {
		func = CHAR(STRING_ELT(rfunc, 0));
		transform(func.begin(), func.end(), func.begin(), ::tolower);
	}

	if (!strcmp(func.c_str(), Interv_var::FUNC_NAMES[Interv_var::DIST])) {
		var.val_func = Interv_var::DIST;

		double dist_margin = 0;

		if (!Rf_isNull(rparams)) {
			if (Rf_isReal(rparams) && Rf_length(rparams) == 1)
				dist_margin = REAL(rparams)[0];
			else if (Rf_isInteger(rparams) && Rf_length(rparams) == 1)
				dist_margin = INTEGER(rparams)[0];
			else
				verror("Virtual track %s: invalid parameters used for function %s", vtrack.c_str(), func.c_str());
		}
		if (dist_margin < 0)
			verror("Virtual track %s, function %s: margin cannot be a negative number", vtrack.c_str(), func.c_str());

		var.dist_margin = dist_margin * 0.5;
		var.sintervs.swap(intervs1d);
		var.sintervs.sort();
		// The nearest-neighbor index (built lazily per chromosome) supersedes the
		// old end-sorted scan, so eintervs is no longer needed here.

		if (var.dist_margin) {
			// if dist_margin is not zero => we are measuring distances from the centers of the interval, therefore the intervals cannot overlap
			for (GIntervals::const_iterator iinterv = var.sintervs.begin() + 1; iinterv < var.sintervs.end(); ++iinterv) {
				if (iinterv->do_touch(*(iinterv - 1)))
					verror("Virtual track %s: intervals are overlapping and hence incompatible with %s function having non-zero (%g) margin", vtrack.c_str(), func.c_str(), var.dist_margin);
			}
		}
	} else if (!strcmp(func.c_str(), Interv_var::FUNC_NAMES[Interv_var::DIST_CENTER])) {
		var.val_func = Interv_var::DIST_CENTER;

		if (!Rf_isNull(rparams))
			verror("Virtual track %s: function %s does not accept any parameters", vtrack.c_str(), func.c_str());

		var.dist_margin = 0.;
		var.sintervs.swap(intervs1d);
		var.sintervs.sort();
		// Overlapping source intervals are allowed: the nearest-neighbor index
		// resolves a query-bin center that falls inside several intervals to the
		// one with the nearest center.
	} else if (!strcmp(func.c_str(), Interv_var::FUNC_NAMES[Interv_var::DIST_EDGE])) {
		var.val_func = Interv_var::DIST_EDGE;

		if (!Rf_isNull(rparams))
			verror("Virtual track %s: function %s does not accept any parameters", vtrack.c_str(), func.c_str());

		var.dist_margin = 0.;
		var.sintervs.swap(intervs1d);
		var.sintervs.sort();
		// Overlapping intervals are allowed for edge-to-edge distance; the
		// nearest-neighbor index replaces the old end-sorted scan (no eintervs).
	} else if (!strcmp(func.c_str(), Interv_var::FUNC_NAMES[Interv_var::COVERAGE])) {
        var.val_func = Interv_var::COVERAGE;

        if (!Rf_isNull(rparams))
            verror("Virtual track %s: function %s does not accept any parameters", vtrack.c_str(), func.c_str());

        var.dist_margin = 0.;
        var.sintervs.swap(intervs1d);
        var.sintervs.sort();
        var.sintervs.unify_overlaps(); // Unify overlaps since we want total coverage
	
	} else if (!strcmp(func.c_str(), Interv_var::FUNC_NAMES[Interv_var::NEIGHBOR_COUNT])) {
		var.val_func = Interv_var::NEIGHBOR_COUNT;

		double dist_margin = 0;

		if (!Rf_isNull(rparams)) {
			if (Rf_isReal(rparams) && Rf_length(rparams) == 1)
				dist_margin = REAL(rparams)[0];
			else if (Rf_isInteger(rparams) && Rf_length(rparams) == 1)
				dist_margin = INTEGER(rparams)[0];
			else
				verror("Virtual track %s: invalid parameters used for function %s", vtrack.c_str(), func.c_str());
		}
		if (dist_margin < 0)
			verror("Virtual track %s, function %s: distance cannot be a negative number", vtrack.c_str(), func.c_str());

		// distances between intervals are whole numbers: a fraction of the margin reaches no further source
		var.dist_margin = std::floor(dist_margin);
		var.sintervs.swap(intervs1d);
		var.sintervs.sort();

		const GenomeChromKey &chromkey = m_iu.get_chromkey();

		// Create expanded intervals but do NOT unify them
		var.eintervs.clear();
		var.eintervs.reserve(var.sintervs.size());
		for (const auto &interv : var.sintervs) {
			double expanded_start = static_cast<double>(interv.start) - var.dist_margin;
			double expanded_end = static_cast<double>(interv.end) + var.dist_margin;

			int64_t new_start = expanded_start < 0.0 ? 0 : static_cast<int64_t>(std::floor(expanded_start));
			uint64_t chrom_size = chromkey.get_chrom_size(interv.chromid);
			double chrom_size_d = static_cast<double>(chrom_size);
			if (expanded_end > chrom_size_d)
				expanded_end = chrom_size_d;

			int64_t new_end = static_cast<int64_t>(std::ceil(expanded_end));
			if (new_end < new_start)
				new_end = new_start;

			var.eintervs.push_back(GInterval(interv.chromid, new_start, new_end, interv.strand));
		}
		var.eintervs.sort();

		var.emax_end.resize(var.eintervs.size());
		for (size_t i = 0; i < var.eintervs.size(); ++i)
			var.emax_end[i] = i && var.eintervs[i - 1].chromid == var.eintervs[i].chromid ?
				max(var.emax_end[i - 1], var.eintervs[i].end) : var.eintervs[i].end;
	} else {
		verror("Virtual track %s: invalid function %s used with intervals", vtrack.c_str(), func.c_str());
	}

	// Attach filter if present
	attach_filter_to_var(rvtrack, vtrack, var);

	return var;
}

TrackExpressionVars::Value_var &TrackExpressionVars::add_vtrack_var_src_value(SEXP rvtrack, const string &vtrack, GIntervals &intervs, vector<float> &vals)
{
	if (intervs.size() != vals.size())
		verror("Virtual track %s: number of intervals (%" PRIu64 ") does not match number of values (%zu)", vtrack.c_str(), intervs.size(), vals.size());

	m_value_vars.push_back(Value_var());
	Value_var &var = m_value_vars.back();

	var.var_name = vtrack;
	Iterator_modifier1D imdf1d;
	parse_imdf(rvtrack, vtrack, &imdf1d, NULL);
	var.imdf1d = add_imdf(imdf1d);

	SEXP rfunc = get_rvector_col(rvtrack, "func", vtrack.c_str(), false);
	SEXP rparams = get_rvector_col(rvtrack, "params", vtrack.c_str(), false);
	string func;

	if (Rf_isNull(rfunc))
		func = Value_var::FUNC_NAMES[Value_var::AVG];
	else {
		func = CHAR(STRING_ELT(rfunc, 0));
		transform(func.begin(), func.end(), func.begin(), ::tolower);
	}

	// Parse function name
	bool func_found = false;
	for (int i = 0; i < Value_var::NUM_FUNCS; i++) {
		if (!strcmp(func.c_str(), Value_var::FUNC_NAMES[i])) {
			var.val_func = static_cast<Value_var::Val_func>(i);
			func_found = true;
			break;
		}
	}

	if (!func_found)
		verror("Virtual track %s: invalid function %s used with value-based intervals", vtrack.c_str(), func.c_str());

	// Parse percentile parameter for quantile function
	var.percentile = 0;
	if (var.val_func == Value_var::QUANTILE) {
		if (Rf_isNull(rparams))
			verror("Virtual track %s: function %s requires percentile parameter", vtrack.c_str(), func.c_str());

		if (Rf_isReal(rparams) && Rf_length(rparams) == 1)
			var.percentile = REAL(rparams)[0];
		else if (Rf_isInteger(rparams) && Rf_length(rparams) == 1)
			var.percentile = INTEGER(rparams)[0];
		else
			verror("Virtual track %s: invalid percentile parameter for function %s", vtrack.c_str(), func.c_str());

		if (!(var.percentile >= 0 && var.percentile <= 1))
			verror("Virtual track %s: percentile must be between 0 and 1, got %g", vtrack.c_str(), var.percentile);
	} else {
		if (!Rf_isNull(rparams))
			verror("Virtual track %s: function %s does not accept any parameters", vtrack.c_str(), func.c_str());
	}

	// Sort intervals and values together
	// Create pairs, sort, then separate
	vector<pair<GInterval, float>> paired;
	paired.reserve(intervs.size());
	for (size_t i = 0; i < intervs.size(); i++) {
		paired.push_back(make_pair(intervs[i], vals[i]));
	}

	sort(paired.begin(), paired.end(), [](const pair<GInterval, float> &a, const pair<GInterval, float> &b) {
		return a.first < b.first;
	});

	// Separate back into sorted intervals and values
	GIntervals sorted_intervals;
	vector<float> sorted_values;
	sorted_intervals.reserve(paired.size());
	sorted_values.reserve(paired.size());
	for (size_t i = 0; i < paired.size(); i++) {
		sorted_intervals.push_back(paired[i].first);
		sorted_values.push_back(paired[i].second);
	}

	// Check for overlaps (Phase 1: error only)
	for (size_t i = 1; i < sorted_intervals.size(); i++) {
		if (sorted_intervals[i-1].chromid == sorted_intervals[i].chromid &&
		    sorted_intervals[i-1].end > sorted_intervals[i].start) {
			verror("Virtual track %s: overlapping intervals detected. Interval at position %zu [%s:%" PRId64 "-%" PRId64 "] overlaps with previous interval [%s:%" PRId64 "-%" PRId64 "]. "
			       "Value-based virtual tracks do not support overlapping intervals.",
			       vtrack.c_str(), i,
			       m_iu.get_chromkey().id2chrom(sorted_intervals[i].chromid).c_str(),
			       sorted_intervals[i].start, sorted_intervals[i].end,
			       m_iu.get_chromkey().id2chrom(sorted_intervals[i-1].chromid).c_str(),
			       sorted_intervals[i-1].start, sorted_intervals[i-1].end);
		}
	}

	// Create the track object
	var.track = make_shared<GenomeTrackInMemory>();

	// The track holds every chromosome's intervals and restricts each query to the query's chromosome
	int chromid = sorted_intervals.empty() ? 0 : sorted_intervals.front().chromid;

	// Initialize track with data
	var.track->init_from_data(sorted_intervals, sorted_values, chromid);

	// The number of values tells an interval without any from one whose sum is NaN (Inf and -Inf)
	var.track->register_function(GenomeTrack1D::SIZE);

	// Register required function
	switch (var.val_func) {
		case Value_var::AVG:
			var.track->register_function(GenomeTrack1D::AVG);
			break;
		case Value_var::MIN:
			var.track->register_function(GenomeTrack1D::MIN);
			break;
		case Value_var::MAX:
			var.track->register_function(GenomeTrack1D::MAX);
			break;
		case Value_var::SUM:
			var.track->register_function(GenomeTrack1D::SUM);
			break;
		case Value_var::LSE:
			var.track->register_function(GenomeTrack1D::LSE);
			break;
		case Value_var::STDDEV:
			var.track->register_function(GenomeTrack1D::STDDEV);
			break;
		case Value_var::QUANTILE:
			var.track->register_quantile(m_iu.max_window_sample(), m_iu.get_quantile_edge_data_size(), m_iu.get_quantile_edge_data_size());
			break;
		case Value_var::NEAREST:
			var.track->register_function(GenomeTrack1D::NEAREST);
			break;
		case Value_var::EXISTS:
			var.track->register_function(GenomeTrack1D::EXISTS);
			break;
		case Value_var::SIZE:
			break;
		case Value_var::FIRST:
			var.track->register_function(GenomeTrack1D::FIRST);
			break;
		case Value_var::LAST:
			var.track->register_function(GenomeTrack1D::LAST);
			break;
		case Value_var::SAMPLE:
			var.track->register_function(GenomeTrack1D::SAMPLE);
			break;
		case Value_var::FIRST_POS_ABS:
		case Value_var::FIRST_POS_REL:
			var.track->register_function(GenomeTrack1D::FIRST_POS);
			break;
		case Value_var::LAST_POS_ABS:
		case Value_var::LAST_POS_REL:
			var.track->register_function(GenomeTrack1D::LAST_POS);
			break;
		case Value_var::SAMPLE_POS_ABS:
		case Value_var::SAMPLE_POS_REL:
			var.track->register_function(GenomeTrack1D::SAMPLE_POS);
			break;
		case Value_var::MIN_POS_ABS:
		case Value_var::MIN_POS_REL:
			var.track->register_function(GenomeTrack1D::MIN_POS);
			break;
		case Value_var::MAX_POS_ABS:
		case Value_var::MAX_POS_REL:
			var.track->register_function(GenomeTrack1D::MAX_POS);
			break;
		case Value_var::WEIGHTED_SUM:
			var.track->register_function(GenomeTrack1D::WEIGHTED_SUM);
			break;
		case Value_var::NUM_FUNCS:
		default:
			// NUM_FUNCS is a sentinel value, not a valid function type
			break;
	}

	// Attach filter if present
	attach_filter_to_var(rvtrack, vtrack, var);

	return var;
}

void TrackExpressionVars::register_track_functions()
{
	for (Track_vars::iterator ivar = m_track_vars.begin(); ivar != m_track_vars.end(); ++ivar) {
		// Skip sequence-based variables since they don't have associated tracks
        if (TrackExpressionVars::is_sequence_based_function(ivar->val_func)) {
            continue;
        }
		GenomeTrack1D *track1d = GenomeTrack::is_1d(ivar->track_n_imdf->type) ? (GenomeTrack1D *)ivar->track_n_imdf->track.get() : NULL;
		GenomeTrack2D *track2d = GenomeTrack::is_2d(ivar->track_n_imdf->type) ? (GenomeTrack2D *)ivar->track_n_imdf->track.get() : NULL;

		switch (ivar->val_func) {
		case Track_var::REG:
		case Track_var::PV:
			if (track1d) {
				track1d->register_function(GenomeTrack1D::AVG);
				// with a filter the parts' means are merged through their value counts
				if (ivar->filter)
					track1d->register_function(GenomeTrack1D::SIZE);
			} else
				track2d->register_function(GenomeTrack2D::AVG);
			break;
		case Track_var::REG_MIN:
		case Track_var::PV_MIN:
			if (track1d)
				track1d->register_function(GenomeTrack1D::MIN);
			else
				track2d->register_function(GenomeTrack2D::MIN);
			break;
		case Track_var::REG_MAX:
		case Track_var::PV_MAX:
			if (track1d)
				track1d->register_function(GenomeTrack1D::MAX);
			else
				track2d->register_function(GenomeTrack2D::MAX);
			break;
		case Track_var::MAX_POS_ABS:
		case Track_var::MAX_POS_REL:
			if (!track1d)
				verror("vtrack functions 'max.pos.abs' and 'max.pos.relative' can only be used on 1D tracks");
			track1d->register_function(GenomeTrack1D::MAX_POS);
			// with a filter the parts are compared by their maxima
			if (ivar->filter)
				track1d->register_function(GenomeTrack1D::MAX);
			break;
		case Track_var::MIN_POS_ABS:
		case Track_var::MIN_POS_REL:
			if (!track1d)
				verror("vtrack functions 'min.pos.abs' and 'min.pos.relative' can only be used on 1D tracks");
			track1d->register_function(GenomeTrack1D::MIN_POS);
			// with a filter the parts are compared by their minima
			if (ivar->filter)
				track1d->register_function(GenomeTrack1D::MIN);
			break;
		case Track_var::REG_NEAREST:
			track1d->register_function(GenomeTrack1D::NEAREST);
			// with a filter the parts' means are merged through their value counts
			if (ivar->filter) {
				track1d->register_function(GenomeTrack1D::AVG);
				track1d->register_function(GenomeTrack1D::SIZE);
			}
			break;
		case Track_var::STDDEV:
			track1d->register_function(GenomeTrack1D::STDDEV);
			// with a filter the parts' results are merged through their counts and means
			if (ivar->filter) {
				track1d->register_function(GenomeTrack1D::AVG);
				track1d->register_function(GenomeTrack1D::SIZE);
			}
			break;
		case Track_var::SUM:
			track1d->register_function(GenomeTrack1D::SUM);
			break;
		case Track_var::LSE:
			if (!track1d)
				verror("vtrack function 'lse' can only be used on 1D tracks");
			track1d->register_function(GenomeTrack1D::LSE);
			break;
		case Track_var::QUANTILE:
			if (track1d)
				track1d->register_quantile(m_iu.max_window_sample(), m_iu.get_quantile_edge_data_size(), m_iu.get_quantile_edge_data_size());
			else
				track2d->register_quantile(m_iu.max_window_sample(), m_iu.get_quantile_edge_data_size(), m_iu.get_quantile_edge_data_size());
			break;
		case Track_var::WEIGHTED_SUM:
			if (track1d)
				track1d->register_function(GenomeTrack1D::WEIGHTED_SUM);
			else
				track2d->register_function(GenomeTrack2D::WEIGHTED_SUM);
			break;
		case Track_var::OCCUPIED_AREA:
			track2d->register_function(GenomeTrack2D::OCCUPIED_AREA);
			break;
		case Track_var::EXISTS:
			if (track1d)
				track1d->register_function(GenomeTrack1D::EXISTS);
			else
				track2d->register_function(GenomeTrack2D::EXISTS);
			break;
		case Track_var::SIZE:
			if (track1d)
				track1d->register_function(GenomeTrack1D::SIZE);
			else
				track2d->register_function(GenomeTrack2D::SIZE);
			break;
		case Track_var::SAMPLE:
			if (!track1d) {
				track2d->register_function(GenomeTrack2D::SAMPLE);
				break;
			}
			track1d->register_function(GenomeTrack1D::SAMPLE);
			// with a filter one part's draw is kept with chance proportional to the part's value count
			if (ivar->filter)
				track1d->register_function(GenomeTrack1D::SIZE);
			break;
		case Track_var::SAMPLE_POS_ABS:
		case Track_var::SAMPLE_POS_REL:
			if (!track1d)
				verror("vtrack functions 'sample.pos.abs' and 'sample.pos.relative' can only be used on 1D tracks");
			track1d->register_function(GenomeTrack1D::SAMPLE_POS);
			if (ivar->filter)
				track1d->register_function(GenomeTrack1D::SIZE);
			break;
		case Track_var::FIRST:
			if (track1d)
				track1d->register_function(GenomeTrack1D::FIRST);
			else
				track2d->register_function(GenomeTrack2D::FIRST);
			break;
		case Track_var::FIRST_POS_ABS:
		case Track_var::FIRST_POS_REL:
			if (!track1d)
				verror("vtrack functions 'first.pos.abs' and 'first.pos.relative' can only be used on 1D tracks");
			track1d->register_function(GenomeTrack1D::FIRST_POS);
			break;
		case Track_var::LAST:
			if (track1d)
				track1d->register_function(GenomeTrack1D::LAST);
			else
				track2d->register_function(GenomeTrack2D::LAST);
			break;
		case Track_var::LAST_POS_ABS:
		case Track_var::LAST_POS_REL:
			if (!track1d)
				verror("vtrack functions 'last.pos.abs' and 'last.pos.relative' can only be used on 1D tracks");
			track1d->register_function(GenomeTrack1D::LAST_POS);
			break;
		// Sequence-based functions work directly on sequences, no need to register track functions
		default:
			if (!TrackExpressionVars::is_sequence_based_function((Track_var::Val_func)ivar->val_func))
				verror("Unrecognized virtual track function");
			break;
		}

			if (ivar->track_n_imdf->type == GenomeTrack::ARRAYS) {
				GenomeTrackArrays *track = (GenomeTrackArrays *)ivar->track_n_imdf->track.get();
				if (ivar->track_n_imdf->slice_func == GenomeTrackArrays::S_QUANTILE) 
					track->set_slice_quantile(ivar->track_n_imdf->slice_percentile, m_iu.max_window_sample(), m_iu.get_quantile_edge_data_size(), m_iu.get_quantile_edge_data_size(),
											  ivar->track_n_imdf->slice);
			else 
				track->set_slice_function(ivar->track_n_imdf->slice_func, ivar->track_n_imdf->slice);
		}
	}
}

void TrackExpressionVars::init(const TrackExpressionIteratorBase &expr_itr)
{
	if (!m_unresolved_row_edits.empty())
		verror("Virtual track %s: its edits address rows of the iterator (a 'row' table), which only "
			   "gextract applies, with an intervals data frame as both the intervals and the iterator: "
			   "gextract(expr, lib, iterator = lib)", m_unresolved_row_edits.c_str());
	if (expr_itr.is_2d() && !m_function_vars.empty())
		verror("Virtual track %s: a function source needs a 1D scope and iterator", m_function_vars.front().var_name.c_str());

	m_object_track = NULL;
	if (expr_itr.is_2d()) {
		const string *value_track = ((const TrackExpression2DIterator &)expr_itr).value_track();
		if (value_track) {
			for (Track_n_imdf &track_n_imdf : m_track_n_imdfs) {
				if ((track_n_imdf.type == GenomeTrack::RECTS || track_n_imdf.type == GenomeTrack::POINTS) && !track_n_imdf.imdf2d &&
					track2path(m_iu.get_env(), track_n_imdf.name) == *value_track)
					m_object_track = &track_n_imdf;
			}
		}
	}

	m_has_sequence_vars = m_has_track_vars = false;
	for (const Track_var &var : m_track_vars) {
		if (is_sequence_based_function(var.val_func))
			m_has_sequence_vars = true;
		else
			m_has_track_vars = true;
	}

	// First validate iterator compatibility
	for (Track_vars::const_iterator itrack_var = m_track_vars.begin(); itrack_var != m_track_vars.end(); ++itrack_var)
	{
	    // Sequence-based variables have no track: under a 2D iterator they need a dimension projection
        if (TrackExpressionVars::is_sequence_based_function(itrack_var->val_func)) {
            if (expr_itr.is_1d() && itrack_var->seq_imdf1d && itrack_var->seq_imdf1d->dim != Iterator_modifier1D::DIM_NONE)
                verror("Virtual track %s: 1D iterator is used for a virtual track that specifies dimension projection and hence expects 2D iterators", itrack_var->var_name.c_str());
            if (expr_itr.is_2d() && (!itrack_var->seq_imdf1d || itrack_var->seq_imdf1d->dim == Iterator_modifier1D::DIM_NONE))
                verror("Virtual track %s: 2D iterator is used without explicit dimension projection", itrack_var->var_name.c_str());
            continue;
        }

		if (expr_itr.is_1d())
		{
			if (GenomeTrack::is_1d(itrack_var->track_n_imdf->type) && itrack_var->track_n_imdf->imdf1d && itrack_var->track_n_imdf->imdf1d->dim != Iterator_modifier1D::DIM_NONE)
				verror("Virtual track %s: 1D iterator is used for a virtual track that specifies dimension projection and hence expects 2D iterators", itrack_var->var_name.c_str());
			if (GenomeTrack::is_2d(itrack_var->track_n_imdf->type))
			{
				if (itrack_var->var_name == itrack_var->track_n_imdf->name)
					verror("1D iterator is applied to a 2D track %s", itrack_var->track_n_imdf->name.c_str());
				verror("Virtual track %s: 1D iterator is applied to a 2D track %s", itrack_var->var_name.c_str(), itrack_var->track_n_imdf->name.c_str());
			}
		}
		else if (expr_itr.is_2d() && GenomeTrack::is_1d(itrack_var->track_n_imdf->type) && (!itrack_var->track_n_imdf->imdf1d || itrack_var->track_n_imdf->imdf1d->dim == Iterator_modifier1D::DIM_NONE))
		{
			if (itrack_var->var_name == itrack_var->track_n_imdf->name)
				verror("2D iterator is applied to a 1D track %s without explicit dimension projection", itrack_var->track_n_imdf->name.c_str());
			verror("Virtual track %s: 2D iterator is applied to a 1D track %s without explicit dimension projection", itrack_var->var_name.c_str(), itrack_var->track_n_imdf->name.c_str());
		}
	}

	for (Interv_vars::const_iterator iinterv_var = m_interv_vars.begin(); iinterv_var != m_interv_vars.end(); ++iinterv_var)
	{
		if (expr_itr.is_1d() && iinterv_var->imdf1d && iinterv_var->imdf1d->dim != Iterator_modifier1D::DIM_NONE)
			verror("Virtual track %s: 1D iterator is used for a virtual track that specifies dimension projection and hence expects 2D iterators", iinterv_var->var_name.c_str());
		else if (expr_itr.is_2d() && (!iinterv_var->imdf1d || iinterv_var->imdf1d->dim == Iterator_modifier1D::DIM_NONE))
			verror("Virtual track %s: 2D iterator is used without explicit dimension projection", iinterv_var->var_name.c_str());
	}

	for (Value_vars::const_iterator ivalue_var = m_value_vars.begin(); ivalue_var != m_value_vars.end(); ++ivalue_var)
	{
		if (expr_itr.is_1d() && ivalue_var->imdf1d && ivalue_var->imdf1d->dim != Iterator_modifier1D::DIM_NONE)
			verror("Virtual track %s: 1D iterator is used for a virtual track that specifies dimension projection and hence expects 2D iterators", ivalue_var->var_name.c_str());
		if (expr_itr.is_2d() && (!ivalue_var->imdf1d || ivalue_var->imdf1d->dim == Iterator_modifier1D::DIM_NONE))
			verror("Virtual track %s: 2D iterator is used without explicit dimension projection", ivalue_var->var_name.c_str());
	}

	// Collect non-PWM tracks that need file checking
	vector<string> track_names;
	vector<GenomeTrack::Type> track_types;

	for (Track_vars::const_iterator ivar = m_track_vars.begin(); ivar != m_track_vars.end(); ++ivar)
	{
		// Skip sequence-based tracks
		if (TrackExpressionVars::is_sequence_based_function(ivar->val_func))
		{
			continue;
		}
		track_names.push_back(ivar->track_n_imdf->name);
		track_types.push_back(ivar->track_n_imdf->type);
	}

	// Do track file validation only for non-PWM tracks
	if (!track_names.empty())
	{
		try
		{
			for (vector<string>::const_iterator itrack_name = track_names.begin(); itrack_name != track_names.end(); ++itrack_name)
			{
				string trackpath(track2path(m_iu.get_env(), *itrack_name));
				GenomeTrack::Type track_type = track_types[itrack_name - track_names.begin()];
				const GenomeTrack::ChromFiles &files = m_iu.get_chrom_files(trackpath);
				unsigned binsize = 0;

				for (const GenomeTrack::ChromFiles::File &file : files.files())
				{
					if (!file.link && (GenomeTrack::is_1d(track_type) ? file.chromid < 0 : file.chromid1 < 0))
						verror("Track %s: file %s is not named by a chromosome%s\n", itrack_name->c_str(), file.name.c_str(),
							   GenomeTrack::is_1d(track_type) ? "" : " pair");
				}

				if (GenomeTrack::is_1d(track_type))
				{
					GenomeTrackFixedBin gtrack_fbin;
					vector<int> chromids = files.chromids();

					if (track_type == GenomeTrack::FIXED_BIN)
						files.read_sizes(chromids);

					for (vector<int>::const_iterator ichromid = chromids.begin(); ichromid != chromids.end(); ++ichromid)
					{
						int chromid = *ichromid;

						if (track_type == GenomeTrack::FIXED_BIN)
						{
							// Metadata-only: this loop only validates bin_size
							// consistency, so skip the mmap setup that init_read
							// otherwise does. With many tracks × many
							// chromosomes the per-call open + mmap + madvise +
							// close was dominating gextract setup time.
							gtrack_fbin.init_read_metadata(files.path(chromid).c_str(), chromid, &files);
							if (ichromid == chromids.begin())
							{
								binsize = gtrack_fbin.get_bin_size();
							}
							else if (binsize != gtrack_fbin.get_bin_size())
								verror("Track %s: bin size of chroms %s and %s differ (%d and %d respectively)",
									   itrack_name->c_str(), m_iu.id2chrom(*(ichromid - 1)).c_str(),
									   m_iu.id2chrom(chromid).c_str(), binsize, gtrack_fbin.get_bin_size());
						}
					}
				}
				else if (GenomeTrack::is_2d(track_type))
					files.chrom_pairs();  // two files of a pair are an error
			}
		}
		catch (TGLException &e)
		{
			verror("%s\n", e.msg());
		}
	}

	// Handle percentile variables initialization
	for (Track_vars::iterator ivar = m_track_vars.begin(); ivar != m_track_vars.end(); ++ivar)
	{
		if (ivar->requires_pv)
		{
			// load binned_pvals
			SEXP val;
			Binned_pv &pv = ivar->pv_binned;
			string pv_fname(track2path(m_iu.get_env(), ivar->track_n_imdf->name) + "/vars/pv.percentiles");

			if (access(pv_fname.c_str(), R_OK) < 0 && errno == ENOENT)
			{
                char command[1000];

				REprintf("Preparing track %s for percentiles queries\n", ivar->track_n_imdf->name.c_str());
				snprintf(command, sizeof(command),
						 "{ "
						 "    .ginteractive = getOption(\".ginteractive\")\n"
						 "    tryCatch({\n"
						 "            options(.ginteractive = FALSE)\n"
						 "            misha:::.gtrack.prepare.pvals(\"%s\")\n"
						 "        },\n"
						 "        finally = { options(.ginteractive = .ginteractive) })"
						 " }",
						 ivar->track_n_imdf->name.c_str());
                run_in_R(command, m_iu.get_env());
			}

			rprotect(val = RSaneUnserialize(pv_fname.c_str()));
			SEXPCleaner val_cleaner(val);
			SEXP breaks = Rf_getAttrib(val, Rf_install("breaks"));

			if (breaks == R_NilValue || !Rf_isReal(breaks) || Rf_length(breaks) != Rf_length(val))
				verror("File %s is in invalid format.", pv_fname.c_str());

			// A track with no values at all gets the table c(1, 1) with breaks c(NaN, NaN), in files
			// written by any version. Leave it empty: the track has no value to look up, and
			// TrackVarProcessor gives NaN for an empty table.
			// Only an all-NaN table is that one; BinFinder rejects any other NaN break.
			bool all_nan_breaks = Rf_length(breaks) > 0;
			for (int i = 0; i < Rf_length(breaks); ++i)
				all_nan_breaks &= std::isnan(REAL(breaks)[i]);
			if (!all_nan_breaks) {
				pv.bins.assign(REAL(val), REAL(val) + Rf_length(val));
				pv.binfinder.init(REAL(breaks), Rf_length(breaks));
			}
		}
	}
}

// Rf_allocVector does not initialise a REALSXP, and TrackExprScanner::begin
// evaluates every track expression against these buffers before any data has
// been written into them, purely to learn whether the expression returns a
// vector of the requested length. Left as-is that probe runs the user's
// expression over uninitialised memory: valgrind reports it, the outcome is
// not reproducible, and an expression that errors or warns on particular
// values can fail for reasons that have nothing to do with the user's data.
// NaN is misha's "no data" value, so the probe sees something every track
// expression already has to cope with.
static void init_eval_buf(SEXP rvar, unsigned size)
{
	double *v = REAL(rvar);
	std::fill(v, v + size, numeric_limits<double>::quiet_NaN());
}

void TrackExpressionVars::define_r_vars(unsigned size)
{
	for (Track_vars::iterator ivar = m_track_vars.begin(); ivar != m_track_vars.end(); ivar++) {
		rprotect(ivar->rvar = RSaneAllocVector(REALSXP, size));
		init_eval_buf(ivar->rvar, size);
		Rf_defineVar(Rf_install(ivar->var_name.c_str()), ivar->rvar, m_iu.get_env());
		ivar->var = REAL(ivar->rvar);
	}
	for (Interv_vars::iterator ivar = m_interv_vars.begin(); ivar != m_interv_vars.end(); ivar++) {
		rprotect(ivar->rvar = RSaneAllocVector(REALSXP, size));
		init_eval_buf(ivar->rvar, size);
		Rf_defineVar(Rf_install(ivar->var_name.c_str()), ivar->rvar, m_iu.get_env());
		ivar->var = REAL(ivar->rvar);
	}
	for (Value_vars::iterator ivar = m_value_vars.begin(); ivar != m_value_vars.end(); ivar++) {
		rprotect(ivar->rvar = RSaneAllocVector(REALSXP, size));
		init_eval_buf(ivar->rvar, size);
		Rf_defineVar(Rf_install(ivar->var_name.c_str()), ivar->rvar, m_iu.get_env());
		ivar->var = REAL(ivar->rvar);
	}
	for (Function_var &var : m_function_vars) {
		rprotect(var.rvar = RSaneAllocVector(REALSXP, size));
		init_eval_buf(var.rvar, size);
		Rf_defineVar(Rf_install(var.var_name.c_str()), var.rvar, m_iu.get_env());
		var.var = REAL(var.rvar);
	}
}

// The call misha:::.gvtrack_function_values(name, chromid, start, end, row, sub_pos, sub_base, row_edits).
// Runs under R_ToplevelExec (RSaneAlloc), so it only allocates.
static SEXP function_values_call(SEXP name, SEXP chromid, SEXP start, SEXP end, SEXP row, SEXP sub_pos, SEXP sub_base,
								 SEXP row_edits)
{
	return RSaneAlloc([&]() {
		SEXP head = PROTECT(Rf_lang3(Rf_install(":::"), Rf_install("misha"), Rf_install(".gvtrack_function_values")));
		SEXP args = PROTECT(Rf_cons(end, Rf_list4(row, sub_pos, sub_base, row_edits)));
		args = PROTECT(Rf_cons(name, Rf_cons(chromid, Rf_cons(start, args))));
		SEXP call = Rf_lcons(head, args);
		UNPROTECT(3);
		return call;
	});
}

void TrackExpressionVars::set_function_vars(const GInterval *intervals, unsigned num_intervals, const GInterval *scope_intervals,
											const int64_t *scope_idx, const vector<SeqSubstitution> *subs)
{
	static const char BASES[] = "ACGT";
	const GenomeChromKey &chromkey = m_iu.get_chromkey();
	vector<unsigned> slots;
	vector<GInterval> parts;

	for (Function_var &var : m_function_vars) {
		const unsigned depth = protect_depth();

		slots.clear();
		for (unsigned i = 0; i < num_intervals; ++i) {
			const int64_t start = max(intervals[i].start + var.sshift, (int64_t)0);
			const int64_t end = min(intervals[i].end + var.eshift, (int64_t)chromkey.get_chrom_size(intervals[i].chromid));
			if (start < end)
				slots.push_back(i);
			else
				var.var[i] = numeric_limits<double>::quiet_NaN();
		}
		if (slots.empty())
			continue;

		const R_xlen_t n = slots.size();
		SEXP rname = rprotect_ptr(RSaneAllocVector(STRSXP, 1));
		SET_STRING_ELT(rname, 0, RSaneMkChar(var.var_name.c_str()));
		SEXP rchromid = rprotect_ptr(RSaneAllocVector(INTSXP, n));
		SEXP rstart = rprotect_ptr(RSaneAllocVector(REALSXP, n));
		SEXP rend = rprotect_ptr(RSaneAllocVector(REALSXP, n));
		SEXP rrow = rprotect_ptr(RSaneAllocVector(REALSXP, n));
		SEXP rsub_pos = R_NilValue;
		SEXP rsub_base = R_NilValue;
		if (subs) {
			rsub_pos = rprotect_ptr(RSaneAllocVector(REALSXP, n));
			rsub_base = rprotect_ptr(RSaneAllocVector(INTSXP, n));
		}

		for (R_xlen_t k = 0; k < n; ++k) {
			const GInterval &interval = intervals[slots[k]];
			INTEGER(rchromid)[k] = interval.chromid + 1;
			REAL(rstart)[k] = (double)max(interval.start + var.sshift, (int64_t)0);
			REAL(rend)[k] = (double)min(interval.end + var.eshift, (int64_t)chromkey.get_chrom_size(interval.chromid));
			REAL(rrow)[k] = (double)(m_iu.get_orig_interv_idx(scope_intervals[slots[k]]) + 1);
			if (subs) {
				const SeqSubstitution &sub = (*subs)[scope_idx[slots[k]]];
				const char *base = sub.base ? strchr(BASES, sub.base) : NULL;
				REAL(rsub_pos)[k] = (double)sub.pos;
				INTEGER(rsub_base)[k] = base ? (int)(base - BASES) : -1;
			}
		}

		SEXP call = rprotect_ptr(function_values_call(rname, rchromid, rstart, rend, rrow, rsub_pos, rsub_base, var.row_edits));
		SEXP res = eval_in_R(call, m_iu.get_env());
		if (!Rf_isReal(res) || Rf_xlength(res) != n)
			verror("Virtual track %s: invalid values of the function source", var.var_name.c_str());

		for (R_xlen_t k = 0; k < n; ++k) {
			// one float per interval, as the values of an in-memory value source
			var.var[slots[k]] = (double)(float)REAL(res)[k];
			if (var.filter) {
				// as a value source: no value on an interval the filter covers whole
				const GInterval &interval = intervals[slots[k]];
				parts.clear();
				var.filter->subtract(GInterval(interval.chromid, (int64_t)REAL(rstart)[k], (int64_t)REAL(rend)[k], 0), parts);
				if (parts.empty())
					var.var[slots[k]] = numeric_limits<double>::quiet_NaN();
			}
		}
		runprotect_to(depth);
	}
}

bool TrackExpressionVars::is_sequence_track_n_imdf(const Track_n_imdf &track_n_imdf) const
{
	for (Track_vars::const_iterator ivar = m_track_vars.begin(); ivar != m_track_vars.end(); ++ivar) {
		if (ivar->track_n_imdf == &track_n_imdf &&
			TrackExpressionVars::is_sequence_based_function(ivar->val_func))
			return true;
	}

	return false;
}

void TrackExpressionVars::reset_shared_1d_track_masters()
{
	m_shared_1d_track_masters.clear();
}

shared_ptr<GenomeTrack> TrackExpressionVars::init_1d_track_with_shared_backend(const string &filename, int chromid, GenomeTrack::Type type, int dim)
{
	if (!is_shared_1d_backend_enabled() || !supports_shared_1d_backend(type))
		return create_and_init_1d_track(filename, chromid, type);

	const BackendKey backend_key{type, chromid, filename, dim};

	shared_ptr<GenomeTrack> master_track;
	auto imaster = m_shared_1d_track_masters.find(backend_key);
	if (imaster == m_shared_1d_track_masters.end()) {
		master_track = create_and_init_1d_track(filename, chromid, type);
		if (!master_track)
			return shared_ptr<GenomeTrack>();
		m_shared_1d_track_masters.emplace(backend_key, master_track);
	} else
		master_track = imaster->second;

	shared_ptr<GenomeTrack> dependent_track = create_dependent_1d_track(type, master_track);
	return dependent_track ? dependent_track : master_track;
}

void TrackExpressionVars::start_chrom(const GInterval &interval)
{
	reset_shared_1d_track_masters();

	// Precompute sequence-only flags (avoids O(N*M) scan in set_vars hot loop)
	for (Track_n_imdfs::iterator itn = m_track_n_imdfs.begin(); itn != m_track_n_imdfs.end(); ++itn)
		itn->has_only_sequence_functions = is_sequence_track_n_imdf(*itn);

	for (Track_n_imdfs::iterator itrack_n_imdf = m_track_n_imdfs.begin(); itrack_n_imdf != m_track_n_imdfs.end(); ++itrack_n_imdf)
	{
		if (itrack_n_imdf->has_only_sequence_functions)
			continue;

		try
		{
			string track_dir = track2path(m_iu.get_env(), itrack_n_imdf->name);
			string filename(m_iu.get_chrom_files(track_dir).path(interval.chromid));

			// For indexed tracks, reuse the persistent backend to avoid
			// re-mmapping the entire track.dat on every chromosome transition.
			const IndexedBackendKey idx_key{itrack_n_imdf->type, track_dir, Iterator_modifier1D::DIM_NONE};
			auto idx_it = m_indexed_track_backends.find(idx_key);

			if (idx_it != m_indexed_track_backends.end()) {
				// Reuse existing indexed track object — init_read reuses the mmap
				shared_ptr<GenomeTrack> master = idx_it->second;
				if (itrack_n_imdf->type == GenomeTrack::FIXED_BIN) {
					static_cast<GenomeTrackFixedBin *>(master.get())->init_read(filename.c_str(), interval.chromid);
				} else if (itrack_n_imdf->type == GenomeTrack::SPARSE) {
					static_cast<GenomeTrackSparse *>(master.get())->init_read(filename.c_str(), interval.chromid);
				}
				const BackendKey bk{itrack_n_imdf->type, interval.chromid, filename, Iterator_modifier1D::DIM_NONE};
				m_shared_1d_track_masters.emplace(bk, master);
				shared_ptr<GenomeTrack> dependent = create_dependent_1d_track(itrack_n_imdf->type, master);
				itrack_n_imdf->track = dependent ? dependent : master;
			} else {
				shared_ptr<GenomeTrack> new_track = init_1d_track_with_shared_backend(filename, interval.chromid, itrack_n_imdf->type, Iterator_modifier1D::DIM_NONE);
				if (!new_track) {
					verror("Internal error: track %s of type %s is not supported by 1D iterators",
						   itrack_n_imdf->name.c_str(), GenomeTrack::TYPE_NAMES[itrack_n_imdf->type]);
				}
				itrack_n_imdf->track = new_track;

				// If this is an indexed track, add to persistent cache.
				// Use the cached get_track_index() rather than a fresh stat()
				// on every chromosome transition.
				if (GenomeTrack::get_track_index(track_dir) && supports_shared_1d_backend(itrack_n_imdf->type)) {
					const BackendKey bk{itrack_n_imdf->type, interval.chromid, filename, Iterator_modifier1D::DIM_NONE};
					auto master_it = m_shared_1d_track_masters.find(bk);
					if (master_it != m_shared_1d_track_masters.end()) {
						m_indexed_track_backends.emplace(idx_key, master_it->second);
					} else {
						// Shared backends disabled — cache the track directly
						m_indexed_track_backends.emplace(idx_key, new_track);
						// The other vtracks of this track (other shifts or functions) read the cached object
						// through dependents, which overwrite its values; read it the same way.
						shared_ptr<GenomeTrack> dependent = create_dependent_1d_track(itrack_n_imdf->type, new_track);
						if (dependent)
							itrack_n_imdf->track = dependent;
					}
				}
			}
		}
		catch (TGLException &e)
		{
			verror("%s\n", e.msg());
		}
	}

	// Every shift of a dense track is read ahead through the first one's object: they read one file
	unordered_map<string, GenomeTrackFixedBin *> read_ahead_tracks;
	for (Track_n_imdf &track_n_imdf : m_track_n_imdfs) {
		track_n_imdf.read_ahead_track = nullptr;
		if (track_n_imdf.type == GenomeTrack::FIXED_BIN && !track_n_imdf.has_only_sequence_functions && !track_n_imdf.imdf2d &&
			track_n_imdf.track)
			track_n_imdf.read_ahead_track =
				read_ahead_tracks.emplace(track_n_imdf.name, (GenomeTrackFixedBin *)track_n_imdf.track.get()).first->second;
	}
	register_track_functions();

	// Invalidate PWM scorer caches on chromosome change
	for (Track_vars::iterator ivar = m_track_vars.begin(); ivar != m_track_vars.end(); ++ivar) {
		if (ivar->pwm_scorer) {
			ivar->pwm_scorer->invalidate_cache();
		}
	}

	// Invalidate Potts scorer caches on chromosome change, and free their
	// encoded stretch of the previous chromosome
	for (Track_vars::iterator ivar = m_track_vars.begin(); ivar != m_track_vars.end(); ++ivar) {
		if (ivar->potts_scorer) {
			ivar->potts_scorer->invalidate_cache();
			ivar->potts_scorer->release_chunk();
		}
	}
}

void TrackExpressionVars::start_chrom(const GInterval2D &interval)
{
	unordered_map<BackendKey, shared_ptr<GenomeTrack>, BackendKeyHash> prev_shared_1d_track_masters;
	prev_shared_1d_track_masters.swap(m_shared_1d_track_masters);
	const bool shared_1d_backend_enabled = is_shared_1d_backend_enabled();

	for (Track_n_imdfs::iterator itrack_n_imdf = m_track_n_imdfs.begin(); itrack_n_imdf != m_track_n_imdfs.end(); ++itrack_n_imdf) {
		try {
			if (GenomeTrack::is_1d(itrack_n_imdf->type)) {
				int chromid = 0;

				if (itrack_n_imdf->imdf1d->dim == Iterator_modifier1D::DIM1)
					chromid = interval.chromid1();
				else if (itrack_n_imdf->imdf1d->dim == Iterator_modifier1D::DIM2)
					chromid = interval.chromid2();
				else
					verror("Internal error: no 2D to 1D conversion for track %s", itrack_n_imdf->name.c_str());

				// Part of the keys below: the DIM1 and DIM2 projections get independent masters
				const int dim = itrack_n_imdf->imdf1d->dim;
				const bool track_supports_shared_backend = supports_shared_1d_backend(itrack_n_imdf->type);
				const bool should_manage_shared_masters = track_supports_shared_backend &&
					(shared_1d_backend_enabled || !prev_shared_1d_track_masters.empty() || !m_shared_1d_track_masters.empty());

				string track_dir;
				string filename;
				if (chromid != itrack_n_imdf->imdf1d->interval.chromid || should_manage_shared_masters) {
					track_dir = track2path(m_iu.get_env(), itrack_n_imdf->name);
					filename = m_iu.get_chrom_files(track_dir).path(chromid);
				}

				if (chromid != itrack_n_imdf->imdf1d->interval.chromid) {
					// For indexed tracks, reuse the persistent backend to avoid re-mmapping.
					const IndexedBackendKey idx_key{itrack_n_imdf->type, track_dir, dim};
					auto idx_it = m_indexed_track_backends.find(idx_key);

					if (idx_it != m_indexed_track_backends.end()) {
						shared_ptr<GenomeTrack> master = idx_it->second;
						if (itrack_n_imdf->type == GenomeTrack::FIXED_BIN)
							static_cast<GenomeTrackFixedBin *>(master.get())->init_read(filename.c_str(), chromid);
						else if (itrack_n_imdf->type == GenomeTrack::SPARSE)
							static_cast<GenomeTrackSparse *>(master.get())->init_read(filename.c_str(), chromid);
						const BackendKey bk{itrack_n_imdf->type, chromid, filename, dim};
						m_shared_1d_track_masters.emplace(bk, master);
						shared_ptr<GenomeTrack> dependent = create_dependent_1d_track(itrack_n_imdf->type, master);
						itrack_n_imdf->track = dependent ? dependent : master;
					} else {
						shared_ptr<GenomeTrack> new_track = init_1d_track_with_shared_backend(filename, chromid, itrack_n_imdf->type, dim);
						if (!new_track) {
							verror("Internal error: track %s of type %s is not supported by 1D iterators (projected from 2D)",
								   itrack_n_imdf->name.c_str(), GenomeTrack::TYPE_NAMES[itrack_n_imdf->type]);
						}
						itrack_n_imdf->track = new_track;

						// If indexed, add to persistent cache. Use the cached
						// get_track_index() to avoid a stat() per chromosome.
						if (GenomeTrack::get_track_index(track_dir) && supports_shared_1d_backend(itrack_n_imdf->type)) {
							const BackendKey bk{itrack_n_imdf->type, chromid, filename, dim};
							auto master_it = m_shared_1d_track_masters.find(bk);
							if (master_it != m_shared_1d_track_masters.end()) {
								m_indexed_track_backends.emplace(idx_key, master_it->second);
							} else {
								// Shared backends disabled — cache the track directly
								m_indexed_track_backends.emplace(idx_key, new_track);
								// read it through a dependent, as the other vtracks of the track do (see start_chrom above)
								shared_ptr<GenomeTrack> dependent = create_dependent_1d_track(itrack_n_imdf->type, new_track);
								if (dependent)
									itrack_n_imdf->track = dependent;
							}
						}
					}
				} else if (should_manage_shared_masters) {
					const BackendKey backend_key{itrack_n_imdf->type, chromid, filename, dim};
					auto imaster = m_shared_1d_track_masters.find(backend_key);

					if (imaster != m_shared_1d_track_masters.end()) {
						shared_ptr<GenomeTrack> new_track = create_dependent_1d_track(itrack_n_imdf->type, imaster->second);
						itrack_n_imdf->track = new_track ? new_track : imaster->second;
					} else {
						auto iprev_master = prev_shared_1d_track_masters.find(backend_key);
						if (iprev_master != prev_shared_1d_track_masters.end()) {
							m_shared_1d_track_masters.emplace(backend_key, iprev_master->second);
						} else {
							shared_ptr<GenomeTrack> new_track = init_1d_track_with_shared_backend(filename, chromid, itrack_n_imdf->type, dim);
							if (!new_track) {
								verror("Internal error: track %s of type %s is not supported by 1D iterators (projected from 2D)",
									   itrack_n_imdf->name.c_str(), GenomeTrack::TYPE_NAMES[itrack_n_imdf->type]);
							}
							itrack_n_imdf->track = new_track;
						}
					}
				}
			} else if (!m_interval2d.is_same_chrom(interval)) {
				string filename(m_iu.get_chrom_files(track2path(m_iu.get_env(), itrack_n_imdf->name)).path(interval.chromid1(), interval.chromid2()));
				if (itrack_n_imdf->type == GenomeTrack::RECTS) {
					auto t = make_shared<GenomeTrackRectsRects>(m_iu.get_track_chunk_size(), m_iu.get_track_num_chunks());
					t->init_read(filename.c_str(), interval.chromid1(), interval.chromid2());
					itrack_n_imdf->track = t;
				} else if (itrack_n_imdf->type == GenomeTrack::POINTS) {
					auto t = make_shared<GenomeTrackRectsPoints>(m_iu.get_track_chunk_size(), m_iu.get_track_num_chunks());
					t->init_read(filename.c_str(), interval.chromid1(), interval.chromid2());
					itrack_n_imdf->track = t;
				} else if (itrack_n_imdf->type == GenomeTrack::COMPUTED) {
					auto t = make_shared<GenomeTrackComputed>(m_groot, m_iu.get_track_chunk_size(), m_iu.get_track_num_chunks());
					t->init_read(filename.c_str(), interval.chromid1(), interval.chromid2());
					itrack_n_imdf->track = t;
				} else
					verror("Internal error: track %s of type %s is not supported by 2D iterators", itrack_n_imdf->name.c_str(), GenomeTrack::TYPE_NAMES[itrack_n_imdf->type]);
			}
		} catch (TGLException &e) {
			verror("%s\n", e.msg());
		}
	}
	register_track_functions();

	// Invalidate PWM scorer caches on chromosome change
	for (Track_vars::iterator ivar = m_track_vars.begin(); ivar != m_track_vars.end(); ++ivar) {
		if (ivar->pwm_scorer) {
			ivar->pwm_scorer->invalidate_cache();
		}
	}

	// Invalidate Potts scorer caches on chromosome change, and free their
	// encoded stretch of the previous chromosome
	for (Track_vars::iterator ivar = m_track_vars.begin(); ivar != m_track_vars.end(); ++ivar) {
		if (ivar->potts_scorer) {
			ivar->potts_scorer->invalidate_cache();
			ivar->potts_scorer->release_chunk();
		}
	}
}

void TrackExpressionVars::set_vars(const GInterval &interval, unsigned idx)
{
    if (m_interval1d.chromid != interval.chromid) {
        start_chrom(interval);
	}

	m_interval1d = interval;

    for (Iterator_modifiers1D::iterator iimdf = m_imdfs1d.begin(); iimdf != m_imdfs1d.end(); ++iimdf)
        iimdf->transform(interval, m_iu.get_chromkey());

    set_vars(idx);
}

void TrackExpressionVars::set_vars(const GInterval2D &interval, const DiagonalBand &band, unsigned idx, const float *object_val)
{
	if (!m_interval2d.is_same_chrom(interval))
		start_chrom(interval);

	m_interval2d = interval;
	m_band = band;

    for (Iterator_modifiers1D::iterator iimdf = m_imdfs1d.begin(); iimdf != m_imdfs1d.end(); ++iimdf) {
        iimdf->transform(interval, m_iu.get_chromkey());
    }

    for (Iterator_modifiers2D::iterator iimdf = m_imdfs2d.begin(); iimdf != m_imdfs2d.end(); ++iimdf) {
        iimdf->transform(interval, m_iu.get_chromkey());
    }

	m_object_val = object_val;
	set_vars(idx);
	m_object_val = NULL;
}

void TrackExpressionVars::set_vars(unsigned idx)
{
	// Setup tracks (read intervals for non-sequence-based tracks)
	for (Track_n_imdfs::iterator itrack_n_imdf = m_track_n_imdfs.begin(); itrack_n_imdf != m_track_n_imdfs.end(); ++itrack_n_imdf)
	{
		if (itrack_n_imdf->has_only_sequence_functions)
			continue;
		try {
				if (GenomeTrack::is_2d(itrack_n_imdf->type)) {
					if (itrack_n_imdf->imdf2d) {
						if (!itrack_n_imdf->imdf2d->out_of_range)
							((GenomeTrack2D *)itrack_n_imdf->track.get())->read_interval(itrack_n_imdf->imdf2d->interval, m_band);
					} else if (!m_object_val || &*itrack_n_imdf != m_object_track ||
							   !((GenomeTrack2D *)itrack_n_imdf->track.get())->read_object(m_interval2d, m_band, *m_object_val))
						((GenomeTrack2D *)itrack_n_imdf->track.get())->read_interval(m_interval2d, m_band);
				} else {
					if (itrack_n_imdf->imdf1d) {
						if (!itrack_n_imdf->imdf1d->out_of_range)
							((GenomeTrack1D *)itrack_n_imdf->track.get())->read_interval(itrack_n_imdf->imdf1d->interval);
					} else
						((GenomeTrack1D *)itrack_n_imdf->track.get())->read_interval(m_interval1d);
				}
		} catch (TGLException &e) {
			verror("%s", e.msg());
		}
		}

	// Process sequence-based variables first (PWM, kmer, masked)
	if (m_has_sequence_vars)
		m_sequence_processor->process_sequence_vars(m_track_vars, m_interval1d, idx, m_edit_row);

	// Process regular track variables
	if (m_has_track_vars)
		m_track_processor->process_track_vars(m_track_vars, m_interval1d, m_interval2d, m_band, idx);

	// Process interval variables
	if (!m_interv_vars.empty())
		m_interv_processor->process_interv_vars(m_interv_vars, m_interval1d, idx);

	// Process value variables
	if (!m_value_vars.empty())
		m_value_processor->process_value_vars(m_value_vars, m_interval1d, idx);
}


bool TrackExpressionVars::dense_tracks_only() const
{
	if (!m_interv_vars.empty() || !m_value_vars.empty() || !m_function_vars.empty())
		return false;

	for (const Track_var &var : m_track_vars) {
		if (var.val_func != Track_var::REG || var.requires_pv || var.filter)
			return false;

		const Track_n_imdf &track_n_imdf = *var.track_n_imdf;
		if (var.var_name != track_n_imdf.name || track_n_imdf.type != GenomeTrack::FIXED_BIN ||
			track_n_imdf.imdf1d || track_n_imdf.imdf2d || !track_n_imdf.slice.empty())
			return false;
	}
	return true;
}

// The value read_interval() gives an interval of a plain dense track (read_interval_single_function,
// AVG) whose bins are vals[0], ..., vals[n - 1]: the finite values summed in bin order in a double,
// divided by their number and rounded to float, or NaN when there is none.
static inline double avg_of_bins(const float *vals, int64_t n)
{
	double sum = 0;
	uint64_t num_vs = 0;
	for (int64_t i = 0; i < n; ++i) {
		if (std::isfinite(vals[i])) {
			sum += vals[i];
			++num_vs;
		}
	}
	return num_vs ? (double)(float)(sum / num_vs) : (double)numeric_limits<float>::quiet_NaN();
}

// avg_of_bins of four tracks' bins, vals[k][0], ..., vals[k][n[k] - 1], into *avgs[k]: the four sums'
// adds interleaved in one loop, each sum still adding its own track's finite bins in bin order.
static inline void avg_of_bins4(const float *const *vals, const int64_t *n, double *const *avgs)
{
	const float *v0 = vals[0], *v1 = vals[1], *v2 = vals[2], *v3 = vals[3];
	double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
	uint64_t c0 = 0, c1 = 0, c2 = 0, c3 = 0;
	const int64_t num = min(min(n[0], n[1]), min(n[2], n[3]));

	for (int64_t i = 0; i < num; ++i) {
		if (std::isfinite(v0[i])) {
			s0 += v0[i];
			++c0;
		}
		if (std::isfinite(v1[i])) {
			s1 += v1[i];
			++c1;
		}
		if (std::isfinite(v2[i])) {
			s2 += v2[i];
			++c2;
		}
		if (std::isfinite(v3[i])) {
			s3 += v3[i];
			++c3;
		}
	}

	const double sums[4] = {s0, s1, s2, s3};
	const uint64_t counts[4] = {c0, c1, c2, c3};
	for (int k = 0; k < 4; ++k) {
		double sum = sums[k];
		uint64_t num_vs = counts[k];
		for (int64_t i = num; i < n[k]; ++i) {
			if (std::isfinite(vals[k][i])) {
				sum += vals[k][i];
				++num_vs;
			}
		}
		*avgs[k] = num_vs ? (double)(float)(sum / num_vs) : (double)numeric_limits<float>::quiet_NaN();
	}
}

void TrackExpressionVars::set_vars_bins(const GInterval *intervals, int64_t first_bin, int64_t bin_size, unsigned num_bins, unsigned idx)
{
	const GInterval &interval = intervals[num_bins - 1];
	if (m_interval1d.chromid != interval.chromid)
		start_chrom(interval);

	m_interval1d = interval;

	for (Track_var &var : m_track_vars) {
		GenomeTrackFixedBin *track = (GenomeTrackFixedBin *)var.track_n_imdf->track.get();
		const int64_t track_bin_size = track->get_bin_size();
		double *vals = var.var + idx;

		try {
			if (track_bin_size == bin_size) {
				// One bin an interval
				int64_t num_read = 0;
				// in place when the track is mapped
				const float *bin_vals = track->mapped_bins(first_bin, num_bins, num_read);
				if (!bin_vals) {
					num_read = track->read_bins_bulk(first_bin, num_bins, m_bin_vals);
					bin_vals = m_bin_vals.data();
				}

				// The value read_interval() gives for one bin is (float)(0. + v): NaN for a stored NaN
				// or inf, and -0 becomes 0. A bin past the end of the data is NaN.
				for (int64_t i = 0; i < num_read; ++i)
					vals[i] = std::isfinite(bin_vals[i]) ? 0. + bin_vals[i] : numeric_limits<float>::quiet_NaN();
				for (int64_t i = num_read; i < (int64_t)num_bins; ++i)
					vals[i] = numeric_limits<float>::quiet_NaN();
			} else {
				// The track's bins sbin, ..., ebin - 1 of each interval, as read_interval_single_function
				// finds them; in place from one read of the run when the track is mapped
				const int64_t run_sbin = intervals[0].start / track_bin_size;
				const int64_t run_ebin = (int64_t)ceil(interval.end / (double)track_bin_size);
				int64_t num_read = 0;
				const float *bin_vals = track->mapped_bins(run_sbin, run_ebin - run_sbin, num_read);

				for (unsigned i = 0; i < num_bins; ++i) {
					const int64_t sbin = intervals[i].start / track_bin_size;
					const int64_t ebin = (int64_t)ceil(intervals[i].end / (double)track_bin_size);

					if (bin_vals) {
						const int64_t n = min(ebin, run_sbin + num_read) - sbin;
						vals[i] = n > 0 ? avg_of_bins(bin_vals + (sbin - run_sbin), n) : (double)numeric_limits<float>::quiet_NaN();
					} else {
						const int64_t n = track->read_bins_bulk(sbin, ebin - sbin, m_bin_vals);
						vals[i] = avg_of_bins(m_bin_vals.data(), n);
					}
				}
			}
		} catch (TGLException &e) {
			verror("%s", e.msg());
		}
	}
}

void TrackExpressionVars::set_vars_intervals(const GInterval *intervals, unsigned num_intervals)
{
	struct Dense_track {
		GenomeTrackFixedBin *track;
		int64_t              bin_size;
		double              *vals;
	};
	vector<Dense_track> tracks;
	uint64_t budget = ReadAhead::buffer_bytes();

	// a run of intervals of one chromosome at a time
	for (unsigned first = 0, last; first < num_intervals; first = last) {
		const int chromid = intervals[first].chromid;
		for (last = first + 1; last < num_intervals && intervals[last].chromid == chromid; ++last)
			;

		if (m_interval1d.chromid != chromid)
			start_chrom(intervals[first]);
		m_interval1d = intervals[last - 1];
		read_ahead(intervals + first, last - first, budget);

		tracks.clear();
		for (Track_var &var : m_track_vars) {
			GenomeTrackFixedBin *track = (GenomeTrackFixedBin *)var.track_n_imdf->track.get();
			tracks.push_back({track, (int64_t)track->get_bin_size(), var.var});
		}

		// Interval by interval, every track's bins of the interval: the tracks' reads of one interval
		// are independent of each other, which a track at a time over the run would not overlap. Mapped
		// tracks are averaged four at a time in one loop, so that their loads and add chains overlap too.
		try {
			for (unsigned i = first; i < last; ++i) {
				const float *held_vals[4];
				int64_t held_n[4];
				double *held_avgs[4];
				int num_held = 0;

				for (const Dense_track &t : tracks) {
					// the bins read_interval_single_function reads, and its AVG of them
					const int64_t sbin = intervals[i].start / t.bin_size;
					const int64_t ebin = (int64_t)ceil(intervals[i].end / (double)t.bin_size);
					int64_t num_read = 0;
					const float *bin_vals = t.track->mapped_bins(sbin, ebin - sbin, num_read);
					if (!bin_vals) {
						num_read = t.track->read_bins_bulk(sbin, ebin - sbin, m_bin_vals);
						t.vals[i] = avg_of_bins(m_bin_vals.data(), num_read);
						continue;
					}

					held_vals[num_held] = bin_vals;
					held_n[num_held] = num_read;
					held_avgs[num_held] = t.vals + i;
					if (++num_held == 4) {
						avg_of_bins4(held_vals, held_n, held_avgs);
						num_held = 0;
					}
				}

				for (int k = 0; k < num_held; ++k)
					*held_avgs[k] = avg_of_bins(held_vals[k], held_n[k]);
			}
		} catch (TGLException &e) {
			verror("%s", e.msg());
		}
	}
}

bool TrackExpressionVars::reads_dense_tracks() const
{
	for (const Track_n_imdf &track_n_imdf : m_track_n_imdfs) {
		if (track_n_imdf.type == GenomeTrack::FIXED_BIN && !track_n_imdf.imdf2d && !is_sequence_track_n_imdf(track_n_imdf))
			return true;
	}
	return false;
}

void TrackExpressionVars::read_ahead(const GInterval *intervals, unsigned num_intervals, uint64_t &budget)
{
	if (!num_intervals || !budget)
		return;

	const int chromid = intervals[0].chromid;
	if (m_interval1d.chromid != chromid) {
		start_chrom(intervals[0]);
		m_interval1d = intervals[0];
	}

	// all that the shifts of a track read goes in one request: asked for one shift after another, the
	// ranges of a scan along the chromosome would not continue each other
	const int64_t chrom_size = (int64_t)m_iu.get_chromkey().get_chrom_size(chromid);
	for (const Track_n_imdf &track_n_imdf : m_track_n_imdfs) {
		if (!track_n_imdf.read_ahead_track)
			continue;
		const Iterator_modifier1D *imdf = track_n_imdf.imdf1d;
		track_n_imdf.read_ahead_track->add_read_ahead(intervals, num_intervals, imdf ? imdf->sshift : 0,
													  imdf ? imdf->eshift : 0, chrom_size);
	}
	for (const Track_n_imdf &track_n_imdf : m_track_n_imdfs) {
		if (track_n_imdf.read_ahead_track)
			track_n_imdf.read_ahead_track->ask_read_ahead(budget);
	}
}

bool TrackExpressionVars::minmax_tracks_only() const
{
	if (!m_interv_vars.empty() || !m_value_vars.empty() || !m_function_vars.empty() || m_track_vars.empty())
		return false;

	for (const Track_var &var : m_track_vars) {
		if ((var.val_func != Track_var::REG && var.val_func != Track_var::SUM && var.val_func != Track_var::REG_MIN &&
			 var.val_func != Track_var::REG_MAX) || var.filter)
			return false;

		const Track_n_imdf &track_n_imdf = *var.track_n_imdf;
		if (track_n_imdf.type != GenomeTrack::FIXED_BIN || track_n_imdf.imdf2d || !track_n_imdf.slice.empty())
			return false;
	}

	// One function alone takes another path (read_interval_single_function); so would the first read of a track
	// shared with another shift before that one's functions join it, were either alone.
	for (const Track_n_imdf &track_n_imdf : m_track_n_imdfs) {
		uint32_t funcs = 0;
		for (const Track_var &var : m_track_vars) {
			if (var.track_n_imdf == &track_n_imdf)
				funcs |= 1u << var.val_func;
		}
		if (!(funcs & ((1u << Track_var::REG_MIN) | (1u << Track_var::REG_MAX))) || __builtin_popcount(funcs) < 2)
			return false;
	}
	return true;
}

// The avg, sum, min and max read_interval() gives windows of more than one bin a[0], ..., a[na - 1] and
// b[0], ..., b[nb - 1] of a track whose functions hold MIN or MAX and one more (a stored inf is no value):
// the finite values in bin order, summed in a double, the extremes by strict comparison from +-FLT_MAX, the
// sum and the mean rounded to float; NaN without a value. Written to out_a[0..3] and out_b[0..3]. The two
// windows are read in lockstep, so that one's chain of additions runs beside the other's.
static void reduce_two_windows(const float *a, int64_t na, const float *b, int64_t nb, float *out_a, float *out_b)
{
	double sum_a = 0, sum_b = 0;
	int64_t num_a = 0, num_b = 0;
	float min_a = numeric_limits<float>::max(), max_a = -numeric_limits<float>::max();
	float min_b = min_a, max_b = max_a;

	int64_t i = 0;
	for (; i < na && i < nb; ++i) {
		const float va = a[i];
		const float vb = b[i];
		if (std::isfinite(va)) {
			sum_a += va;
			++num_a;
			if (va < min_a)
				min_a = va;
			if (va > max_a)
				max_a = va;
		}
		if (std::isfinite(vb)) {
			sum_b += vb;
			++num_b;
			if (vb < min_b)
				min_b = vb;
			if (vb > max_b)
				max_b = vb;
		}
	}
	for (int64_t j = i; j < na; ++j) {
		const float va = a[j];
		if (std::isfinite(va)) {
			sum_a += va;
			++num_a;
			if (va < min_a)
				min_a = va;
			if (va > max_a)
				max_a = va;
		}
	}
	for (int64_t j = i; j < nb; ++j) {
		const float vb = b[j];
		if (std::isfinite(vb)) {
			sum_b += vb;
			++num_b;
			if (vb < min_b)
				min_b = vb;
			if (vb > max_b)
				max_b = vb;
		}
	}

	const float nan = numeric_limits<float>::quiet_NaN();
	out_a[0] = num_a ? (float)(sum_a / num_a) : nan;
	out_a[1] = num_a ? (float)sum_a : nan;
	out_a[2] = num_a ? min_a : nan;
	out_a[3] = num_a ? max_a : nan;
	if (out_b) {
		out_b[0] = num_b ? (float)(sum_b / num_b) : nan;
		out_b[1] = num_b ? (float)sum_b : nan;
		out_b[2] = num_b ? min_b : nan;
		out_b[3] = num_b ? max_b : nan;
	}
}

void TrackExpressionVars::set_vars_minmax(const GInterval *intervals, unsigned num_intervals, unsigned idx)
{
	const GInterval &interval = intervals[num_intervals - 1];
	if (m_interval1d.chromid != interval.chromid)
		start_chrom(interval);
	m_interval1d = interval;

	const int64_t chrom_size = (int64_t)m_iu.get_chromkey().get_chrom_size(interval.chromid);
	const float nan = numeric_limits<float>::quiet_NaN();

	// the avg, sum, min and max of each interval, for one track and shift at a time
	m_minmax_vals.resize(4 * (size_t)num_intervals);
	float *res = m_minmax_vals.data();

	for (Track_n_imdf &track_n_imdf : m_track_n_imdfs) {
		GenomeTrackFixedBin *track = (GenomeTrackFixedBin *)track_n_imdf.track.get();
		const int64_t bin_size = track->get_bin_size();
		const Iterator_modifier1D *imdf = track_n_imdf.imdf1d;

		// all the chromosome's bins, in place when the track is mapped
		int64_t num_samples = 0;
		const float *bins = track->mapped_bins(0, numeric_limits<int64_t>::max(), num_samples);

		// The bins sbin, ..., ebin - 1 read_interval() reads for interval i shifted as Iterator_modifier1D::transform
		// shifts it, or false when the shifted interval is out of range. (end + bin_size - 1) / bin_size is
		// read_interval's ceil(end / (double)bin_size) for any end below 2^53.
		auto window = [&](unsigned i, int64_t &sbin, int64_t &ebin) {
			int64_t start = intervals[i].start;
			int64_t end = intervals[i].end;
			if (imdf) {
				start = max(start + imdf->sshift, (int64_t)0);
				end = min(end + imdf->eshift, chrom_size);
				if (start >= end)
					return false;
			}
			sbin = start / bin_size;
			ebin = (end + bin_size - 1) / bin_size;
			return true;
		};

		try {
			for (unsigned i = 0; i < num_intervals; ++i) {
				float *out = res + 4 * (size_t)i;
				int64_t sbin, ebin;

				if (!window(i, sbin, ebin)) {
					out[0] = out[1] = out[2] = out[3] = nan;
					continue;
				}

				if (ebin == sbin + 1) {
					// one bin: its value itself for every function (-0 stays -0), NaN for a stored NaN or inf or past the data
					float v = nan;
					if (bins) {
						if (sbin < num_samples)
							v = bins[sbin];
					} else if (track->read_bins_bulk(sbin, 1, m_bin_vals))
						v = m_bin_vals[0];
					out[0] = out[1] = out[2] = out[3] = std::isfinite(v) ? v : nan;
					continue;
				}

				if (!bins) {
					const int64_t n = track->read_bins_bulk(sbin, ebin - sbin, m_bin_vals);
					reduce_two_windows(m_bin_vals.data(), n, nullptr, 0, out, nullptr);
					continue;
				}

				// with the next interval when it reads more than one bin too
				int64_t sbin2, ebin2;
				if (i + 1 < num_intervals && window(i + 1, sbin2, ebin2) && ebin2 > sbin2 + 1) {
					reduce_two_windows(bins + min(sbin, num_samples), min(ebin, num_samples) - sbin,
									   bins + min(sbin2, num_samples), min(ebin2, num_samples) - sbin2, out, out + 4);
					++i;
				} else
					reduce_two_windows(bins + min(sbin, num_samples), min(ebin, num_samples) - sbin, nullptr, 0, out, nullptr);
			}
		} catch (TGLException &e) {
			verror("%s", e.msg());
		}

		for (Track_var &var : m_track_vars) {
			if (var.track_n_imdf != &track_n_imdf)
				continue;
			const int k = var.val_func == Track_var::REG ? 0 : var.val_func == Track_var::SUM ? 1 : var.val_func == Track_var::REG_MIN ? 2 : 3;
			for (unsigned i = 0; i < num_intervals; ++i)
				var.var[idx + i] = res[4 * (size_t)i + k];
		}
	}
}

std::vector<std::pair<int64_t, int64_t>> TrackExpressionVars::seq_read_offsets() const
{
	std::vector<std::pair<int64_t, int64_t>> offs;
	for (const Track_var &var : m_track_vars) {
		const GenomeSeqScorer *scorer =
			var.pwm_scorer ? (const GenomeSeqScorer *)var.pwm_scorer.get() :
			var.potts_scorer ? (const GenomeSeqScorer *)var.potts_scorer.get() :
			var.pwm_edit_distance_scorer ? (const GenomeSeqScorer *)var.pwm_edit_distance_scorer.get() :
			var.pwm_lse_edit_distance_scorer ? (const GenomeSeqScorer *)var.pwm_lse_edit_distance_scorer.get() :
			var.kmer_counter ? (const GenomeSeqScorer *)var.kmer_counter.get() :
			var.masked_counter ? (const GenomeSeqScorer *)var.masked_counter.get() : nullptr;
		if (!scorer)
			continue;
		const int64_t sshift = var.seq_imdf1d ? var.seq_imdf1d->sshift : 0;
		const int64_t eshift = var.seq_imdf1d ? var.seq_imdf1d->eshift : 0;
		offs.emplace_back(sshift, eshift + scorer->read_extension());
	}
	return offs;
}
