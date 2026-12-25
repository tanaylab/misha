#include <algorithm>
#include <cstdint>
#include <limits>
#include <unistd.h>

#include "TrackExpressionTrackRectsIterator.h"
#include "rdbutils.h"

TrackExpressionTrackRectsIterator::TrackExpressionTrackRectsIterator(IntervUtils &iu) :
	TrackExpression2DIterator(INTERVALS2D),
	m_iu(iu),
	m_chrom_files(NULL),
	m_chromkey((GenomeChromKey *)&iu.get_chromkey()),
	m_track_rects(iu.get_track_chunk_size(), iu.get_track_num_chunks()),
	m_track_points(iu.get_track_chunk_size(), iu.get_track_num_chunks()),
	m_track_computed(rdb::get_groot(iu.get_env()), iu.get_track_chunk_size(), iu.get_track_num_chunks())
{}

bool TrackExpressionTrackRectsIterator::begin(const string &track_dir, GenomeTrack::Type track_type, GIntervalsFetcher2D &scope, const DiagonalBand &band, uint64_t max_data_size)
{
	m_track = NULL;
	m_track_dir = track_dir;
	m_chrom_files = &m_iu.get_chrom_files(track_dir);
	m_track_type = track_type;

	TrackExpression2DIterator::begin(scope, band);

	m_max_data_size = max_data_size;

	m_intersection.clear();
	m_intersected_objs_indices.clear();
	m_iintersection = m_intersection.end();

	m_isend = false;
	m_scope_idx = 0;
	m_start_scope_idx = 0;
	m_scope_started = false;
	m_chromid1 = -1;
	m_chromid2 = -1;
	m_obj_alone = m_last_alone = false;
	m_obj_val = 0;

	return next();
}

bool TrackExpressionTrackRectsIterator::next()
{
	if (isend())
		return false;

	while (1) {
		if (m_iintersection != m_intersection.end()) {
			m_last_interval = GInterval2D(m_chromid1, m_chromid2, *m_iintersection);
			m_scope_chrom_idx = m_intersected_objs_indices[m_iintersection - m_intersection.begin()];
			m_last_scope_interval = m_scope_qtree.get_objs()[m_scope_chrom_idx];
			m_scope_idx = m_start_scope_idx + m_scope_chrom_idx;
			// a part that is the whole leaf is read from the statistics kept in the tree
			m_last_alone = m_obj_alone && !m_obj_leaf.is_inside(*m_iintersection);
			++m_iintersection;
			return true;
		}

		if (m_track && !m_track->is_end_interval()) {
			uint64_t scope_idx;
			bool in_band;

			if (m_track->cur_scope(scope_idx, in_band)) {
				// One scope interval contains the object and no other one intersects it: what
				// m_scope_qtree.intersect() gives then, without the search
				Rectangle r(m_track->cur_interval());

				m_intersection.clear();
				m_intersected_objs_indices.clear();
				if (in_band || m_band.do_contain(r) || m_band.do_intersect(r)) {
					if (!in_band && !m_band.do_contain(r))
						m_band.shrink2intersected(r);
					m_intersection.push_back(r);
					m_intersected_objs_indices.push_back(scope_idx);
				}
			} else if (m_band.is_non_empty_area())
				m_scope_qtree.intersect(m_track->cur_interval(), m_band, m_intersection, m_intersected_objs_indices);
			else
				m_scope_qtree.intersect(m_track->cur_interval(), m_intersection, m_intersected_objs_indices);

			if (m_intersection.empty())
				m_iintersection = m_intersection.end();
			else {
				m_iintersection = m_intersection.begin();
				m_obj_alone = m_track->cur_object(m_obj_val, m_obj_leaf);
			}

			m_track->next_interval();
			continue;
		}

		if (m_scope_started && m_scope->isend())
			break;

		if (m_chromid1 < 0)
			m_chromid1 = m_chromid2 = 0;
		else if (!m_scope->get_next_chroms(&m_chromid1, &m_chromid2))
			break;

		// A per-pair track lists all its files, so a pair without one has nothing to read; an
		// indexed track lists none
		if ((m_band.is_non_empty_area() && m_chromid1 != m_chromid2) || !m_scope->size(m_chromid1, m_chromid2) ||
			(!m_chrom_files->files().empty() && !m_chrom_files->exists(m_chromid1, m_chromid2)))
		{
			m_track = NULL;
			continue;
		}

		string track_filename = m_chrom_files->path(m_chromid1, m_chromid2);

		if (m_track_type == GenomeTrack::RECTS) {
			m_track_rects.init_read(track_filename.c_str(), m_chromid1, m_chromid2);
			m_track = &m_track_rects;
		} else if (m_track_type == GenomeTrack::POINTS) {
			m_track_points.init_read(track_filename.c_str(), m_chromid1, m_chromid2);
			m_track = &m_track_points;
		} else if (m_track_type == GenomeTrack::COMPUTED) {
			m_track_computed.init_read(track_filename.c_str(), m_chromid1, m_chromid2);
			m_track = &m_track_computed;
		} else
			verror("Invalid track type %d used in TrackExpressionTrackRectsIterator", (int)m_track_type);

		// In indexed format, per-pair files don't exist, so we can't use access().
		// init_read() sets has_data_for_pair() for both indexed and per-pair paths.
		if (!m_track->has_data_for_pair()) {
			m_track = NULL;
			continue;
		}

		m_scope->begin_chrom_iter(m_chromid1, m_chromid2);
		m_scope_started = true;

		// only the objects that the scope intervals of the pair reach are read
		m_scope_rects.clear();
		m_scope_qtree.reset(0, 0, m_chromkey->get_chrom_size(m_chromid1), m_chromkey->get_chrom_size(m_chromid2));
		for (; !m_scope->isend_chrom(); m_scope->next_in_chrom()) {
			if (m_scope_qtree.get_num_objs() >= m_max_data_size)
				verror("2D iterator run out of memory limit for storing scope intevals for (%s, %s).\n"
					   "To reduce memory usage please choose a smaller intervals set.\n"
					   "Note: the memory limit is controlled via %s option (see options, getOptions).",
					   m_chromkey->id2chrom(m_scope->cur_interval().chromid1()).c_str(),
					   m_chromkey->id2chrom(m_scope->cur_interval().chromid2()).c_str(), scope_limit_option());

			const GInterval2D &interval = m_scope->cur_interval();
			m_scope_rects.push_back(Rectangle(interval.start1(), interval.start2(), interval.end1(), interval.end2()));
			m_scope_qtree.insert(interval);
		}

		if (!m_track->begin_interval(m_scope_rects, m_band))
			m_track = NULL;
	}

	end();
	return false;
}

