#ifndef seqpack_PssmSet_h
#define seqpack_PssmSet_h 1

/*=================================================
=================================================*/

#include "DnaPSSM.h"

class PssmSet  {

protected:

	vector<DnaPSSM> m_pssms;

public:

	const DnaPSSM &get_pssm(int id) const {
		return(m_pssms[id]);
	}

	int size() const {
		return(m_pssms.size());
	}

	DnaPSSM &get_pssm(int id);

	void read(const string &key_fn, const string &data_fn, float prior);
};

#endif //PssmSet_h
