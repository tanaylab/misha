#ifndef GENOMECHROMKEY_H_
#define GENOMECHROMKEY_H_

#include <atomic>
#include <cstdint>
#include <memory>
#include <mutex>
#include <stdint.h>
#include <unordered_map>
#include <vector>
#include "HashFunc.h"
#include "TGLException.h"

using namespace std;

// -------------------- GenomeChromKey  -----------------------
// GenomeChromKey manages the mapping between chromosome id and chromosome name.
// !!!!!!!!! IN CASE OF ERROR THIS CLASS THROWS TGLException  !!!!!!!!!!!!!!!!

class GenomeChromKey {
public:
	enum Errors { CHROM_EXISTS, CHROM_NOEXISTS, ID_NOEXISTS, FILE_READ_FAILED, BAD_FILE_FORMAT, NUM_ERRORS };

	GenomeChromKey() : m_id(0) {}

	int           chrom2id(const string &chrom) const;
	int           chrom2id(const char *chrom) const;
	// the id of a chromosome or of an alias of one, -1 if chrom is neither
	int           find_chromid(const string &chrom) const;
	// the id of a chromosome or of an alias added by add_chrom_alias, -1 otherwise: the aliases of
	// the aliases file (set_aliases_file) left out, as track files are not named by them
	int           find_chromid_basic(const string &chrom) const;
	const string &id2chrom(int id) const;
	uint64_t      get_chrom_size(int id) const;
	uint64_t        get_num_chroms() const { return m_id2chrom.size(); }

	void read_chroms_sizes_file(const char *fname);

	// returns id of the new chromosome
	int add_chrom(const string &chrom, uint64_t size);
	void add_chrom_alias(const string &alias, int id);
    void get_aliases(int id, vector<string> &aliases) const;

	// Names a file of more aliases, <groot>/chrom_aliases.tsv, which .compute_chrom_aliases reads
	// too (see read_aliases_file). Its aliases come after the chromosome names
	// and the aliases of add_chrom_alias, which win over them. The file is read when a name is
	// first looked up that is neither a chromosome nor an alias of add_chrom_alias, so a database
	// whose names are given as it names them never reads it.
	void set_aliases_file(const string &path);

private:
	struct Chrom {
		string   name;
		uint64_t size;

		Chrom(const string &_name, uint64_t _size) : name(_name), size(_size) {}
		bool operator<(const Chrom &chrom) const { return name < chrom.name; }
	};

	typedef std::unordered_map<string, int> Name2id;
	typedef std::vector<Chrom> Id2chrom;

	// The aliases file and its aliases, read once (shared by the copies of a key)
	struct AliasesFile {
		string            path;
		std::once_flag    read;
		Name2id           alias2id;
		string            warning;       // what reading the file found wrong in it, if anything
		std::atomic<bool> warned{false};

		explicit AliasesFile(const string &_path) : path(_path) {}
	};

	Name2id    m_name2id;
	Name2id    m_alias2id;
	Id2chrom   m_id2chrom;
	int        m_id;
	std::shared_ptr<AliasesFile> m_aliases_file;

	// the aliases of the aliases file, which is read on the first call
	const Name2id &file_aliases() const;
	void read_aliases_file(AliasesFile &file) const;
	void report_aliases_file_warning(AliasesFile &file) const;
};


// --------------------- implementation -----------------------

inline int GenomeChromKey::add_chrom(const string &name, uint64_t size)
{
	if (m_name2id.find(name) != m_name2id.end())
		TGLError<GenomeChromKey>(CHROM_EXISTS, "Chromosome %s already exists", name.c_str());
	m_name2id[name] = m_id;
	m_id2chrom.push_back(Chrom(name, size));
	return m_id++;
}

inline int GenomeChromKey::chrom2id(const string &name) const
{
	int id = find_chromid(name);
	if (id < 0)
		TGLError<GenomeChromKey>(CHROM_NOEXISTS, "Chromosome \"%s\" does not exist", name.c_str());
	return id;
}

inline int GenomeChromKey::chrom2id(const char *name) const
{
	return chrom2id(string(name));
}

inline int GenomeChromKey::find_chromid_basic(const string &name) const
{
	Name2id::const_iterator iname2id = m_name2id.find(name);
	if (iname2id != m_name2id.end())
		return iname2id->second;
	Name2id::const_iterator ialias2id = m_alias2id.find(name);
	return ialias2id == m_alias2id.end() ? -1 : ialias2id->second;
}

inline int GenomeChromKey::find_chromid(const string &name) const
{
	int id = find_chromid_basic(name);
	if (id >= 0 || !m_aliases_file)
		return id;
	const Name2id &aliases = file_aliases();
	Name2id::const_iterator ialias = aliases.find(name);
	return ialias == aliases.end() ? -1 : ialias->second;
}

inline const string &GenomeChromKey::id2chrom(int id) const
{
	if (id >= (int)m_id2chrom.size()){
		TGLError<GenomeChromKey>(ID_NOEXISTS, "Id %d cannot be mapped to any chromosome", id);
	}
	return m_id2chrom[id].name;
}

inline uint64_t GenomeChromKey::get_chrom_size(int id) const
{
	if (id >= (int)m_id2chrom.size())
		TGLError<GenomeChromKey>(ID_NOEXISTS, "Id %d cannot be mapped to any chromosome", id);
	return m_id2chrom[id].size;
}

inline void GenomeChromKey::add_chrom_alias(const string &alias, int id)
{
	if (alias.empty())
		return;
	if (m_name2id.find(alias) != m_name2id.end())
		return;
	Name2id::const_iterator ialias = m_alias2id.find(alias);
	if (ialias != m_alias2id.end()) {
		if (ialias->second == id)
			return;
		return;
	}
	m_alias2id[alias] = id;
}

inline void GenomeChromKey::get_aliases(int id, vector<string> &aliases) const
{
	aliases.clear();
	for (Name2id::const_iterator it = m_alias2id.begin(); it != m_alias2id.end(); ++it) {
		if (it->second == id)
			aliases.push_back(it->first);
	}
}

#endif /* GENOMECHROMKEY_H_ */
