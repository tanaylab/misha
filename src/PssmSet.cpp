#include "port.h"

#include <algorithm>
#include <fstream>
#include <sstream>

#include "TGLException.h"

#include "PssmSet.h"

DnaPSSM &PssmSet::get_pssm(int id)
{
	if (id < 0 || id >= (int)m_pssms.size())
		TGLError<PssmSet>("Pssm id is out of range");
	return m_pssms[id];
}

// A position of a PSSM from the numbers of the file: turned into probabilities, then the prior is
// added to those, as the pwm virtual track does (DnaPSSM::add_dirichlet_prior)
static DnaProbVec prob_row(float pa, float pc, float pg, float pt, float prior)
{
	const DnaProbVec p(pa, pc, pg, pt);
	if (prior <= 0)
		return p;
	return DnaProbVec(p.get_direct_prob(0) + prior, p.get_direct_prob(1) + prior,
					  p.get_direct_prob(2) + prior, p.get_direct_prob(3) + prior);
}

// The motifs of the .key file: a line of id, name and whether both strands are read for each.
// The .data file has a line for each position: id, position from 0, then the numbers of A, C, G and T,
// in any order. A position without a line is of equal probabilities.
void PssmSet::read(const string &key_fn, const string &data_fn, float prior)
{
	ifstream key(key_fn.c_str());
	ifstream data(data_fn.c_str());

	if (!key)
		TGLError<PssmSet>("Cannot open PSSM file %s", key_fn.c_str());
	if (!data)
		TGLError<PssmSet>("Cannot open PSSM file %s", data_fn.c_str());

	int id;
	string name;
	int bid;

	while (key >> id) {
		if (id < 0)
			TGLError<PssmSet>("PSSM file %s: negative PSSM id %d", key_fn.c_str(), id);
		key >> name >> bid;
		char c = key.get();
		while (key && c != '\n')
			c = key.get();
		if (size() <= id)
			m_pssms.resize(id + 1);
		m_pssms[id].set_bidirect(bid);
	}
	if (!key.eof())
		TGLError<PssmSet>("PSSM file %s: a PSSM id is not a number", key_fn.c_str());

	string line;

	for (int lineno = 1; getline(data, line); ++lineno) {
		if (line.find_first_not_of(" \t\r\v\f") == string::npos)
			continue;

		istringstream fields(line);
		int pos;
		float p[4];

		if (!(fields >> id >> pos >> p[0] >> p[1] >> p[2] >> p[3]))
			TGLError<PssmSet>("PSSM file %s, line %d: expecting a PSSM id, a position and 4 numbers", data_fn.c_str(), lineno);
		if (id < 0 || id >= size())
			TGLError<PssmSet>("PSSM file %s, line %d: PSSM id %d is not in the key file", data_fn.c_str(), lineno, id);
		if (pos < 0)
			TGLError<PssmSet>("PSSM file %s, line %d: negative position %d", data_fn.c_str(), lineno, pos);
		if (*min_element(p, p + 4) < 0)
			TGLError<PssmSet>("PSSM file %s, line %d: negative value", data_fn.c_str(), lineno);

		if ((int)m_pssms[id].size() <= pos)
			m_pssms[id].resize(pos + 1);
		m_pssms[id][pos] = prob_row(p[0], p[1], p[2], p[3], prior);
	}
	if (data.bad())
		TGLError<PssmSet>("Failed to read PSSM file %s", data_fn.c_str());
}
