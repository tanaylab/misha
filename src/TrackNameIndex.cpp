#include <algorithm>
#include <memory>

#include "rdbutils.h"
#include "TrackNameIndex.h"

using namespace std;

TrackNameIndex::TrackNameIndex(SEXP names)
{
	if (!Rf_isString(names))
		return;

	int n = Rf_length(names);
	m_pos.reserve(n);
	for (int i = 0; i < n; ++i) {
		const char *name = CHAR(STRING_ELT(names, i));
		m_pos[name].push_back(i);
		bool identifier = true;
		for (const char *p = name; *p && identifier; ++p)
			identifier = rdb::is_R_var_char(*p);
		if (*name && !identifier)
			m_other.push_back(i);
	}
}

// The index of GTRACKS kept between calls, and the vector it is of
static shared_ptr<const TrackNameIndex> s_index;
static SEXP s_indexed = NULL;

bool TrackNameIndex::gtracks_indexed(SEXP gtracks)
{
	return s_index && s_indexed == gtracks;
}

shared_ptr<const TrackNameIndex> TrackNameIndex::gtracks(SEXP gtracks)
{
	// The indexed vector is kept from the GC while it is cached, so that another vector cannot be
	// allocated at its address. R code does not modify it in place: find_in_misha() marks what it
	// returns as not mutable, and so does C_gtrack_listed().
	static const shared_ptr<const TrackNameIndex> s_no_names = make_shared<const TrackNameIndex>(R_NilValue);

	if (!Rf_isString(gtracks))
		return s_no_names;
	if (!s_index || s_indexed != gtracks) {
		s_index = make_shared<const TrackNameIndex>(gtracks);
		if (s_indexed)
			R_ReleaseObject(s_indexed);
		R_PreserveObject(gtracks);
		s_indexed = gtracks;
	}
	return s_index;
}

const vector<int> *TrackNameIndex::find(const string &name) const
{
	auto it = m_pos.find(name);
	return it == m_pos.end() ? NULL : &it->second;
}

void TrackNameIndex::find_names(const string &expr, SEXP names, vector<int> &pos) const
{
	pos.clear();

	// A name made of R variable characters stands with no such character right before or after
	// it: it is a whole run of them.
	string run;
	for (size_t i = 0; i < expr.size(); ) {
		if (!rdb::is_R_var_char(expr[i])) {
			++i;
			continue;
		}
		size_t start = i;
		while (i < expr.size() && rdb::is_R_var_char(expr[i]))
			++i;
		run.assign(expr, start, i - start);
		const vector<int> *p = find(run);
		if (p)
			pos.insert(pos.end(), p->begin(), p->end());
	}

	for (int iname : m_other) {
		string name = CHAR(STRING_ELT(names, iname));
		uint64_t at = 0;

		while ((at = expr.find(name, at)) != string::npos) {
			uint64_t end = at + name.size();
			if ((!at || !rdb::is_R_var_char(expr[at - 1])) && (end == expr.size() || !rdb::is_R_var_char(expr[end]))) {
				pos.push_back(iname);
				break;
			}
			at += name.size();
		}
	}

	sort(pos.begin(), pos.end());
	pos.erase(unique(pos.begin(), pos.end()), pos.end());
}

extern "C" {

// Whether the string `_name` is one of the track names `_gtracks` (GTRACKS): TRUE or FALSE as
// _name %in% _gtracks gives, or NULL when the caller is to ask %in% itself. %in% compares one name
// with every name of the vector, 0.5 ms for the 68,000 tracks of a large database, and a function
// that takes a track name asks at least once. The answer comes from the index of GTRACKS that
// track expressions are parsed with. A vector that has no index yet gets one only once it was
// asked about PROBES_BEFORE_INDEX times in a row: building an index costs tens of such
// comparisons, and a loop that creates a track and looks up a name in turn has a new vector at
// each lookup. Only a name of plain ASCII is answered: such a name equals an element of the vector
// exactly when their bytes are the same, whatever the encodings of the two.
// No RdbInitializer: it reads and writes only the statics of the index.
SEXP C_gtrack_listed(SEXP _name, SEXP _gtracks)
{
	static const int PROBES_BEFORE_INDEX = 16;
	static SEXP s_probed = NULL;   // compared, never read: the vector may be gone
	static int s_probes = 0;

	if (!Rf_isString(_name) || Rf_xlength(_name) != 1 || !Rf_isString(_gtracks) || STRING_ELT(_name, 0) == NA_STRING)
		return R_NilValue;

	const char *name = CHAR(STRING_ELT(_name, 0));
	for (const char *p = name; *p; ++p) {
		if ((unsigned char)*p & 0x80)
			return R_NilValue;
	}

	bool listed = false;
	try {
		if (!TrackNameIndex::gtracks_indexed(_gtracks)) {
			if (s_probed != _gtracks) {
				s_probed = _gtracks;
				s_probes = 0;
			}
			if (++s_probes < PROBES_BEFORE_INDEX)
				return R_NilValue;
			MARK_NOT_MUTABLE(_gtracks);
		}

		shared_ptr<const TrackNameIndex> index = TrackNameIndex::gtracks(_gtracks);
		const vector<int> *pos = index->find(name);
		// (the name "NA" is not the missing name, which is indexed as "NA")
		for (size_t i = 0; pos && !listed && i < pos->size(); ++i)
			listed = STRING_ELT(_gtracks, (*pos)[i]) != NA_STRING;
	} catch (const bad_alloc &) {
		return R_NilValue;
	}
	return Rf_ScalarLogical(listed);
}

}
