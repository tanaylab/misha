/*
 * StatQuadTreeCached.h
 *
 *  Created on: Jun 24, 2012
 *      Author: hoichman
 */

#ifndef STATQUADTREECACHED_H_
#define STATQUADTREECACHED_H_

#include <cmath>
#include <cstdint>
#include <inttypes.h>

#include <list>
#include <memory>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "DiagonalBand.h"
#include "StatQuadTree.h"
#include "TGLException.h"

// StatQuadTreeCached stores geographical objects and their value and allows efficient retrieval of various
// statistics about these objects.
//
// StatQuadTreeCached is constructed from an existing StatQuadTree. It is intended to supply efficient quering over huge number of objects
// that may or may not be fully loaded to the memory.
//
// StatQuadTreeCached is in many ways similar to StatQuadTree. However there are few important differences:
//
// 1. StatQuadTreeCached must be constructed and serialized prior to use of any "queries" such as get_stat, iterators, etc.
// 2. StatQuadTreeCached is constructed by calling serialize() function that accepts an instance of StatQuadTree and a file.
//    Indeed StatQuadTreeCached cannot exist without writing the whole tree to a file. StatQuadTreeCached also requires an existing StatQuadTree to
//    be constructed from.
// 3. Alternatively StatQuadTreeCached can be constructed and serialized via StatQuadTreeChachedSerializer - an adapter that allows also to
//    construct a tree with enormous number of objects. This can be handy when a StatQuadTree smply does not fit into memory.
// 4. StatQuadTreeCached does not support "insert" operations.
// 5. Unlike StatQuadTree that must be entirely stored in the memory, StatQuadTreeCached may load some parts of the quad tree
//    on demand in order to answer "get_stat" or "do_intersect" queries. Each part that StatQuadTreeCached loads is called a "chunk".
//    Chunks are stored in the memory and can be loaded or unloaded in accordance to their recent usage.
//    Chunk size and the maximal number of chunks StatQuadTreeCached stores at any given moment in the memory is controlled by init() function.
// 6. Even on small trees StatQuadTreeCached may be more efficient than StatQuadTree since it stores objects in the memory in a more compact and
//    efficient way in the memo. This efficiency has a price: as mentioned earlier new objects cannot be inserted to StatQuadTreeCached.
// 7. StatQuadTreeCached replaces StatQuadTree::get_objs() function by an Iterator mechanism. The need to store in the memory all the objects
//    simultaneously is therefore avoided.

template <class T, class Size>
class StatQuadTreeCached {
public:
	template<class U, class V> friend class StatQuadTreeCachedSerializer;

	// nw = North West, ne = North East, se = South East, sw = South West;
	enum { NW, NE, SE, SW, NUM_QUADS };

	typedef T ValueType;

	typedef typename StatQuadTree<T, Size>::Stat Stat;

	// chunk size 0 means there's no caching at all
	StatQuadTreeCached() : m_chunk_size(0), m_max_num_chunks(0), m_num_chunks(0), m_bfile(NULL), m_local2global_id(NULL), m_uptr(NULL), m_base_offset(0) {}
	StatQuadTreeCached(int64_t chunk_size, int64_t max_num_chunks) : m_uptr(NULL), m_base_offset(0) { init(chunk_size, max_num_chunks); }

	~StatQuadTreeCached() { clear(); }

	// Subtrees whose size in bytes exceeds chunk_size will create a separate chunk.
	// max_num_chunks controls the maximal number of chunks stored in the memory at any given moment.
	// chunk_size == 0      => chunk size is unlimited
	// max_num_chunks == 0  => number of chunks in memory is unlimited
	void init(int64_t chunk_size, int64_t max_num_chunks);

	const Rectangle &get_arena() const { return m_root_chunk.top_node->arena; }

	// prior to serialize() file must be open for writing
	void serialize(BufferedFile &file, const StatQuadTree<T, Size> &qtree);

	// prior to unserialize() file must be open for reading;
	// BufferedFile object should remain undestructed until all queries are done
	void unserialize(BufferedFile &file);

	// resets all the data; unserialize must be called before next query
	void clear();

	// returns true if rect intersects any of the rectangles in the quad-tree
	bool do_intersect(const Rectangle &rect);

	// returns the smallest rectangle that holds rect and every object that intersects it
	Rectangle objects_box(const Rectangle &rect);

	// returns statitstics for the given rectangle: weighted sum, occupied area, minimal and maximal value of the object that intersect with rect.
	// An object whose value is NaN adds its area to occupied area and to nan_area, and nothing else: weighted sum, minimum
	// and maximum skip it, as they skip a NaN bin in 1D tracks. The average value is weighted sum / (occupied area - nan_area).
	void get_stat(const Rectangle &rect, Stat &stat, int64_t &nan_area);

	// Works in a similar way as a bandless get_stat. The band further restricts the query area.
	void get_stat(const Rectangle &rect, const DiagonalBand &band, Stat &stat, int64_t &nan_area);

	// What get_stat(rect, stat, nan_area), or get_stat(rect, band, stat, nan_area) for a band, gives when rect lies
	// inside one object of value val that no other object intersects, inside a leaf that holds the object, and rect is
	// not the whole arena of that leaf. The query then reaches the leaves through nodes that are not inside rect and
	// adds this object alone, so no part of the tree is read here.
	static void get_object_stat(double val, const Rectangle &rect, const DiagonalBand *band, Stat &stat, int64_t &nan_area);

	// Calls f(piece, val) for each object of the leaves, piece being the object cut to the arena of its
	// leaf. An object stored in several leaves gives a piece in each, and the pieces partition it
	// (get_stat sums over the same pieces); a point lies in one leaf only. Subtrees whose arena enter(arena)
	// refuses are not read. The leaves come in the order of Iterator.
	template <class Enter, class F>
	void for_each_piece(const Enter &enter, const F &f);

	// Calls f(val) once for each object that intersects rect (and, if band is not NULL, has a cell in both rect and
	// band) until f returns false. val is the value stored with the object. The quads whose common part with rect is
	// empty (or outside the band) are not read; an object comes at the first of the other leaves that holds it.
	template <class F>
	void for_each_object(const Rectangle &rect, const DiagonalBand *band, const F &f);

	uint64_t get_num_objs() const { return m_num_objs; }

	bool empty() const { return !m_num_objs; }

	int64_t get_chunk_size() const { return m_chunk_size; }

	int64_t get_max_num_chunks() const { return m_max_num_chunks; }

	void set_uptr(void *uptr) { m_uptr = uptr; }

	// Set the base offset for indexed format support.
	// When a quad tree is embedded inside a concatenated track.dat file,
	// all stored file positions (fpos) are relative to the start of the
	// pair's data, not the start of track.dat. The base_offset shifts
	// all seek operations to compensate.
	// Must be called BEFORE unserialize().
	void set_base_offset(int64_t offset) { m_base_offset = offset; }

	void debug_print_tree();

private:
	// File format:
	// [num objs]
	// [root chunk start fpos]
	// <chunk 1>
	// <chunk 2>
	//   ...
	// <root chunk>
	//
	// Chunk format:
	//    [chunk size]
	//    [subtree top node offset from chunk start]
	//    NODES and LEAVES
	//
	// Node format:
	//    [struct Node]
	//
	// Leaf format:
	//    [struct Leaf]
	//    [struct Obj] x leaf.num_objs

#pragma pack(push)
#pragma pack(8)

	struct Obj {
		Size      id;
		T         obj;

		Obj(Size _id, const T &_obj) : id(_id), obj(_obj) {}
	};

	struct NodeBase {
		uint8_t   is_leaf;
		Stat      stat;
		Rectangle arena;
	};

	struct Node : public NodeBase {
		int64_t kid_ptr[NUM_QUADS]; // positive values mark offset relative to the beginning of the chunk (nodes withing the chunk);
									// negative values mark the absolute file position of another chunk
	};

	struct Leaf : public NodeBase {
		unsigned  num_objs;
	};

#pragma pack(pop)

	struct Chunk {
		char     *mem;       // ptr to the memory block that holds the chunk
		NodeBase *top_node;  // ptr to the head node/leaf of the subtree
		int64_t   fpos;      // file position associated with the chunk

		Chunk() : mem(NULL), top_node(NULL) {}
	};

	class QuadRetriever {
	public:
		QuadRetriever(StatQuadTreeCached<T, Size> *parent, const Chunk &chunk, int64_t quad_ptr);
		~QuadRetriever();

		NodeBase    *quad() const { return m_quad; }
		const Chunk &chunk() const { return m_chunk; }
		int64_t      quad_ptr() const { return m_quad_ptr; }

	private:
		StatQuadTreeCached<T, Size> *m_parent;
		NodeBase *m_quad;
		Chunk     m_chunk;
		int64_t   m_quad_ptr;
	};

	typedef list<Chunk>                                       Chunks;
	typedef unordered_map<int64_t, typename Chunks::iterator> Fpos2ichunk;
	typedef vector<int64_t>                                   Stacked_chunks_fpos;

	int64_t             m_chunk_size;
	int64_t             m_max_num_chunks;
	int64_t             m_num_chunks;
	BufferedFile       *m_bfile;
	Chunk               m_root_chunk;
	Chunks              m_chunks;      // LRU list of chunks, the front element is the most recently used chunk
	Fpos2ichunk         m_fpos2ichunk;
	uint64_t            m_num_objs;
	vector<Size>       *m_local2global_id; // id map for tree objects (used for qtree serializationg as a chunk)

	// This preserves a chunk identified by fpos to be removed by LRU. Chunks that are in the stack are added here.
	// Since Iterator requires the stack to be preserved between the calls to next(), and other functions such as
	// get_stat() can be invoked meanwhile, it's not enough to save a list of chunks in the stack. We must keep a reference count too.
	Stacked_chunks_fpos m_stacked_chunks_fpos;

	// The quads from the root to the one where the last get_stat() started. A query that lies inside the arena of a
	// quad reaches the objects through that quad alone, so get_stat() starts at the deepest such quad, which it finds
	// from the path of the previous query: the queries of a scan are close to one another.
	vector<QuadRetriever *> m_stat_path;
	void               *m_uptr;
	int64_t             m_base_offset;  // offset into concatenated track.dat for indexed format

	Obj *get_objs(NodeBase *node_base) { return (Obj *)((char *)node_base + sizeof(Leaf)); }

	// Whether no two of the objects of a leaf intersect. False for a leaf of many objects: a leaf holds up to 20
	// unless its arena is a few cells wide or the tree 20 deep.
	static bool leaves_objs_disjoint(const Obj *objs, unsigned num_objs) {
		if (num_objs > 64)
			return false;
		for (unsigned i = 1; i < num_objs; ++i) {
			const T &obj = objs[i].obj;
			const Rectangle rect(obj.get_x1(), obj.get_y1(), obj.get_x2(), obj.get_y2());
			for (unsigned j = 0; j < i; ++j) {
				if (objs[j].obj.do_intersect(rect))
					return false;
			}
		}
		return true;
	}

	// The arena of a quad of a node: the writers split an arena at its middle (StatQuadTree::insert,
	// StatQuadTreeCachedSerializer::serialize_top_tree)
	static Rectangle quad_arena(const Rectangle &arena, int iquad) {
		const int64_t x = (arena.x1 + arena.x2) / 2;
		const int64_t y = (arena.y1 + arena.y2) / 2;
		return iquad == NW ? Rectangle(arena.x1, y, x, arena.y2) :
			   iquad == NE ? Rectangle(x, y, arena.x2, arena.y2) :
			   iquad == SE ? Rectangle(x, arena.y1, arena.x2, y) : Rectangle(arena.x1, arena.y1, x, y);
	}

	// analyzes subtree and serializes it if needed; returns unserialized subtree size in bytes
	int64_t analyze_n_serialize_subtree(BufferedFile &file, const StatQuadTree<T, Size> &qtree, const typename StatQuadTree<T, Size>::Node &node, vector<int64_t> &chunks_fpos);

	// unconditionally serializes subtree, returns top node position relative to chunk_start_fpos
	int64_t serialize_subtree(BufferedFile &file, const StatQuadTree<T, Size> &qtree, const typename StatQuadTree<T, Size>::Node &node, vector<int64_t> &serialized_nodes_fpos, int64_t chunk_start_fpos);

	// serializes quad tree as a chunk (used to construct a huge tree from several subtree where each one is represented as a chunk), returns root chunk position
	int64_t serialize_as_chunk(BufferedFile &file, const StatQuadTree<T, Size> &qtree, vector<Size> &local2global_id);

	// gets a chunk residing at given file position
	const Chunk &get_chunk(int64_t fpos);
	void corrupt_file() const;
	// whether a chunk holds the whole node (with the objects of a leaf) at the given offset
	static bool holds_node(const Chunk &chunk, int64_t offset);
	void release_lru_chunk();
	Chunk &cache_chunk(const Chunk &chunk);

	bool do_intersect(const Chunk &chunk, const NodeBase *node_base, const Rectangle &rect);
	void objects_box(const Chunk &chunk, const NodeBase *node_base, const Rectangle &rect, Rectangle &box);
	void get_stat(const Chunk &chunk, const NodeBase *node_base, const Rectangle &rect, Stat &stat, int64_t &nan_area);
	void get_stat(const Chunk &chunk, const NodeBase *node_base, const Rectangle &rect, const DiagonalBand &band, Stat &stat, int64_t &nan_area);
	template <class Enter, class F>
	void for_each_piece(const Chunk &chunk, NodeBase *node_base, const Enter &enter, const F &f);
	template <class F>
	bool for_each_object(const Chunk &chunk, NodeBase *node_base, const Rectangle &rect, const DiagonalBand *band,
						 unordered_set<Size> &visited, const F &f);
	void update_stat(const T &obj, Stat &stat, const Rectangle &intersection, int64_t &nan_area) const;
	void update_stat(const T &obj, Stat &stat, const Rectangle &intersection, const DiagonalBand &band, int64_t &nan_area) const;
	void update_stat(const NodeBase *node_base, Stat &stat) const;
	static void update_stat(double val, int64_t occupied_area, Stat &stat, int64_t &nan_area);

	// What get_stat() of a node does with a quad whose arena intersects rect
	void get_quad_stat(const QuadRetriever &qr, const Rectangle &rect, Stat &stat, int64_t &nan_area);
	void get_quad_stat(const QuadRetriever &qr, const Rectangle &rect, const DiagonalBand &band, Stat &stat, int64_t &nan_area);

	// Makes m_stat_path the path from the root to the deepest quad whose arena contains rect, and returns that quad
	const QuadRetriever &stat_start(const Rectangle &rect);
	void clear_stat_path();

	void debug_print_tree(const Chunk &chunk, NodeBase *node_base, unsigned depth);

public:
	// This iterator traces the tree. Unlike standard STL iterators you can't copy this iterator nor compare it to another one.
	// Call is_end() to test whether the iterator reached the end.
	class Iterator {
	public:
		Iterator(StatQuadTreeCached<T, Size> *parent) : m_parent(parent), m_has_query(false), m_cur_obj_idx(-1) {}
		~Iterator() { clear_stack(); }

		bool begin(); // returns true if end is not reached yet

		// Iterates only the objects that intersect query, reading only the quads whose arenas intersect it (and
		// the siblings of these quads). Returns true if end is not reached yet.
		bool begin(const Rectangle &query);

		bool next();  // returns true if end is not reached yet
		bool is_end() const { return m_call_stack.empty(); }

		T &operator*() { return cur_obj(); }
		const T &operator*() const { return cur_obj(); }

		T *operator->() { return &cur_obj(); }
		const T *operator->() const { return &cur_obj(); }

		const Rectangle &containing_quad() const { return m_call_stack.back()->quad()->arena; }

		// True if the current object lies inside the arena of its leaf and intersects no other object of the leaf.
		// An object is stored in every leaf whose arena it intersects, so no other object of the tree intersects it.
		bool is_alone();

	private:
		typedef vector<QuadRetriever *> CallStack;

		StatQuadTreeCached<T, Size> *m_parent;
		const NodeBase              *m_checked_leaf{NULL};   // the leaf m_leaf_disjoint is of
		bool                         m_leaf_disjoint{false}; // no two objects of the leaf intersect
		bool                         m_has_query;
		Rectangle                    m_query;
		vector<bool>                 m_obj_used;    // STL implements it as a bit_vector
		CallStack                    m_call_stack;
		int                          m_cur_obj_idx;

		T &cur_obj() { return m_parent->get_objs(m_call_stack.back()->quad())[m_cur_obj_idx].obj; }
		const T &cur_obj() const { return m_parent->get_objs(m_call_stack.back()->quad())[m_cur_obj_idx].obj; }

		void clear_stack();

		// block copy constructor and default operators
		Iterator(const Iterator &) {}
		Iterator &operator=(const Iterator &) { return *this; }
		bool operator==(const Iterator &) { return false; }
	};

	// Gives the objects that intersect a region - the cells of a set of rectangles (the scope) that lie in a band - each
	// once and in the order in which Iterator gives all the objects, reading only the leaves that hold them. It gives
	// some objects that do not intersect the region too. Like Iterator it can be neither copied nor compared.
	//
	// The leaves come in the order of Iterator: depth first, the quads of a node in order. Every writer (StatQuadTree::insert,
	// StatQuadTreeCachedSerializer) splits the arena of a node at its middle into four quads that partition it and
	// stores an object in exactly the leaves whose arenas it intersects. So the first leaf of that order that holds an
	// object O, first(O), where Iterator gives O, is known from arenas alone: a leaf is first(O) if O intersects none
	// of the quads that come before the path of the leaf (is_first). An object that lies inside the arena of a leaf is
	// held by that leaf only, as every point is. No set of the objects met is kept.
	//
	// The walk visits the leaves whose arenas intersect the region and also first(O) of each object O that intersects
	// the region: O is given at first(O) even when that leaf lies off the region. Such leaves are found ahead, by a walk
	// along the edges of the region: O holds a cell a of the region and a cell b of first(O), which is not in the region;
	// on a path of adjacent cells of O from a to b, the last cell in the region has a neighbour outside of it, so its leaf
	// is not one whose cells and their neighbours all lie in one rectangle of the scope and in the band. Only the other
	// leaves of the region are walked for it (is_inner).
	//
	// The arena of a quad that is not visited is computed from the arena of its node, not read: the quad can be in
	// another chunk. A visited quad whose arena is not the computed one is an error.
	class ObjectWalk {
	public:
		ObjectWalk(StatQuadTreeCached<T, Size> *parent) : m_parent(parent) {}
		~ObjectWalk() { clear(); }

		// scope: rectangles inside the arena of the tree. band: of an empty area for none. Returns true if end is not reached yet.
		bool begin(const Rectangles &scope, const DiagonalBand &band);

		bool next();  // returns true if end is not reached yet
		bool is_end() const { return !m_leaf; }

		T &operator*() { return cur_obj(); }
		const T &operator*() const { return cur_obj(); }

		T *operator->() { return &cur_obj(); }
		const T *operator->() const { return &cur_obj(); }

		const Rectangle &containing_quad() const { return m_leaf->quad()->arena; }

		// As Iterator::is_alone()
		bool is_alone();

		// The index of the rectangle of the scope that contains the arena of the leaf of the current object, if no
		// other rectangle of the scope intersects that arena. -1 otherwise.
		int64_t containing_scope() const { return m_leaf_inside; }

		// True if the band contains the arena of the leaf of the current object, or there is no band
		bool is_in_band() const { return m_leaf_in_band; }

	private:
		struct Cell {
			int64_t x, y;
			bool operator<(const Cell &o) const { return x < o.x || (x == o.x && y < o.y); }
			bool operator==(const Cell &o) const { return x == o.x && y == o.y; }
		};

		// A node on the path from the root to the current leaf
		struct Frame {
			QuadRetriever *qr;
			size_t         idx_begin, idx_end;      // of m_idx: the rectangles of the scope that intersect its arena
			size_t         cells_begin, cells_end;  // of m_cells: the cells in its arena
			int64_t        inside;                  // as containing_scope()
			bool           in_band;                 // as is_in_band()
			unsigned       kids;                    // a bit for each quad to visit
			int            quad;                    // the quad visited last

			const Node *node() const { return (const Node *)qr->quad(); }
		};

		StatQuadTreeCached<T, Size> *m_parent;
		Rectangles                   m_scope;
		DiagonalBand                 m_band;
		bool                         m_use_band{false};
		bool                         m_edges{false};    // the walk along the edges of the region
		bool                         m_at_root{false};
		vector<Frame>                m_path;
		vector<uint32_t>             m_idx;
		vector<Cell>                 m_cells;           // a cell of each leaf to visit off the region
		QuadRetriever               *m_leaf{NULL};      // the current leaf
		size_t                       m_leaf_scope{0};   // m_idx from here on: the rectangles of the scope that intersect the leaf
		int64_t                      m_leaf_inside{-1};
		bool                         m_leaf_in_band{false};
		bool                         m_leaf_checked{false};  // m_leaf_disjoint is set
		bool                         m_leaf_disjoint{false}; // no two objects of the leaf intersect
		int                          m_cur_obj_idx{-1};

		static Rectangle rect_of(const T &obj) { return Rectangle(obj.get_x1(), obj.get_y1(), obj.get_x2(), obj.get_y2()); }

		T &cur_obj() { return m_parent->get_objs(m_leaf->quad())[m_cur_obj_idx].obj; }
		const T &cur_obj() const { return m_parent->get_objs(m_leaf->quad())[m_cur_obj_idx].obj; }

		void clear();
		void start(vector<Cell> &cells, bool edges);
		bool in_region(const Rectangle &arena, size_t idx_begin, size_t idx_end) const;
		bool is_inner(const Rectangle &arena, size_t idx_begin, size_t idx_end) const;
		bool to_visit(const Rectangle &arena, const Frame &parent) const;
		QuadRetriever *retrieve(const Chunk &chunk, const Node *node, int iquad) const;
		bool visit(QuadRetriever *qr, const Frame *parent);
		bool next_leaf();
		bool is_first(const Rectangle &obj) const;
		void find_first_leaf(const Rectangle &obj, vector<Cell> &cells, Rectangle &last_arena) const;

		// block copy constructor and default operators
		ObjectWalk(const ObjectWalk &) {}
		ObjectWalk &operator=(const ObjectWalk &) { return *this; }
		bool operator==(const ObjectWalk &) { return false; }
	};

	// This iterator traces the tree and returns the leaves. Unlike standard STL iterators you can't copy this iterator nor compare it to another one.
	// Call is_end() to test whether the iterator reached the end.
	class DensityIterator {
	public:
		DensityIterator(StatQuadTreeCached<T, Size> *parent) : m_parent(parent) {}
		~DensityIterator() { clear_stack(); }

		bool begin(); // returns true if end is not reached yet
		bool next();  // returns true if end is not reached yet
		bool is_end() const { return m_call_stack.empty(); }

		Rectangle &operator*() { return cur_arena(); }
		const Rectangle &operator*() const { return cur_arena(); }

		Rectangle *operator->() { return &cur_arena(); }
		const Rectangle *operator->() const { return &cur_arena(); }

	private:
		typedef vector<QuadRetriever *> CallStack;

		StatQuadTreeCached<T, Size> *m_parent;
		CallStack                    m_call_stack;

		Rectangle &cur_arena() { return m_call_stack.back()->quad()->arena; }
		const Rectangle &cur_arena() const { return m_call_stack.back()->quad()->arena; }

		void clear_stack();

		// block copy constructor and default operators
		DensityIterator(const DensityIterator &) {}
		DensityIterator &operator=(const DensityIterator &) { return *this; }
		bool operator==(const DensityIterator &) { return false; }
	};
};

typedef StatQuadTreeCached<Rectangle_val<float>, uint64_t> RectsQuadTreeCached;
typedef StatQuadTreeCached<Point_val<float>, uint64_t>     PointsQuadTreeCached;

//------------------------------ IMPLEMENTATION ----------------------------------------

//================= QuadRetriever ==================

template <class T, class Size>
StatQuadTreeCached<T, Size>::QuadRetriever::QuadRetriever(StatQuadTreeCached<T, Size> *parent, const Chunk &chunk, int64_t quad_ptr) :
	m_parent(parent)
{
	m_quad_ptr = quad_ptr;

	if (quad_ptr > 0) {    // quad_ptr is a memory offset relative to the beginning of chunk
		if (!holds_node(chunk, quad_ptr))
			m_parent->corrupt_file();
		m_quad = (NodeBase *)(chunk.mem + m_quad_ptr);
		m_chunk = chunk;
	} else {               // quad_ptr is a file position of the chunk
		m_chunk = m_parent->get_chunk(m_quad_ptr);
		m_quad = m_chunk.top_node;
		m_parent->m_stacked_chunks_fpos.push_back(m_quad_ptr);
	}
}

template <class T, class Size>
StatQuadTreeCached<T, Size>::QuadRetriever::~QuadRetriever()
{
	if (m_quad_ptr < 0) {
		// most of the chances that the chunk is at the end of the list, but it might not be the case if two Iterators are used
		if (m_parent->m_stacked_chunks_fpos.back() != m_quad_ptr) {
			Stacked_chunks_fpos::iterator itr = find(m_parent->m_stacked_chunks_fpos.begin(), m_parent->m_stacked_chunks_fpos.end(), m_quad_ptr);
			*itr = m_parent->m_stacked_chunks_fpos.back();
		}
		m_parent->m_stacked_chunks_fpos.pop_back();
	}
}

//================= Iterator ==================

template <class T, class Size>
void StatQuadTreeCached<T, Size>::Iterator::clear_stack()
{
	for (typename CallStack::reverse_iterator icall = m_call_stack.rbegin(); icall != m_call_stack.rend(); ++icall)
		delete *icall;
}

template <class T, class Size>
bool StatQuadTreeCached<T, Size>::Iterator::begin()
{
	clear_stack();
	if (m_parent->empty())  // a file without objects has no chunks
		return false;
	m_call_stack.push_back(new QuadRetriever(m_parent, m_parent->m_root_chunk, m_parent->m_root_chunk.fpos));
	m_cur_obj_idx = -1;
	m_checked_leaf = NULL;
	m_obj_used.resize(m_parent->get_num_objs(), 0);
	return next();
}

template <class T, class Size>
bool StatQuadTreeCached<T, Size>::Iterator::is_alone()
{
	const NodeBase *quad = m_call_stack.back()->quad();
	const Leaf *leaf = (const Leaf *)quad;
	const Obj *objs = m_parent->get_objs(m_call_stack.back()->quad());

	if (m_checked_leaf != quad) {
		m_checked_leaf = quad;
		m_leaf_disjoint = leaves_objs_disjoint(objs, leaf->num_objs);
	}
	return m_leaf_disjoint && objs[m_cur_obj_idx].obj.is_inside(leaf->arena);
}

template <class T, class Size>
bool StatQuadTreeCached<T, Size>::Iterator::begin(const Rectangle &query)
{
	m_has_query = true;
	m_query = query;
	return begin();
}

template <class T, class Size>
bool StatQuadTreeCached<T, Size>::Iterator::next()
{
	int64_t last_quad_ptr = 0;

	++m_cur_obj_idx;

	while (1) {
		if (m_call_stack.empty())
			return false;

		QuadRetriever *qr = m_call_stack.back();

		// just traced down to a quad that is away from the query => go back
		if (m_has_query && !last_quad_ptr && !qr->quad()->arena.do_intersect(m_query)) {
			last_quad_ptr = qr->quad_ptr();
			delete qr;
			m_call_stack.pop_back();
			continue;
		}

		if (qr->quad()->is_leaf) {
			Leaf *leaf = (Leaf *)qr->quad();

			if ((unsigned)m_cur_obj_idx < leaf->num_objs) {
				const Obj &obj = m_parent->get_objs(m_call_stack.back()->quad())[m_cur_obj_idx];
				Size id = obj.id;

				if (id >= m_obj_used.size())
					m_parent->corrupt_file();

				if (m_obj_used[id] || (m_has_query && !obj.obj.do_intersect(m_query))) {
					++m_cur_obj_idx;
					continue;
				}

				m_obj_used[id] = true;
				return true;
			}

			m_cur_obj_idx = 0;
			m_checked_leaf = NULL;   // the memory of the leaf can be released and used again from here on
			last_quad_ptr = qr->quad_ptr();
			delete qr;
			m_call_stack.pop_back();
			continue;
		}

		Node *node = (Node *)qr->quad();

		// tracing up the tree
		if (last_quad_ptr) {
			// all the quads had been explored => go back
			if (last_quad_ptr == node->kid_ptr[NUM_QUADS - 1]) {
				last_quad_ptr = qr->quad_ptr();
				delete qr;
				m_call_stack.pop_back();
				continue;
			}

			for (int iquad = 0; iquad < NUM_QUADS - 1; ++iquad) {
				if (last_quad_ptr == node->kid_ptr[iquad]) {
					// trace down the next kid
					m_call_stack.push_back(new QuadRetriever(m_parent, qr->chunk(), node->kid_ptr[iquad + 1]));
					last_quad_ptr = 0;
					break;
				}
			}
		} else      // trace down the first kid
			m_call_stack.push_back(new QuadRetriever(m_parent, qr->chunk(), node->kid_ptr[0]));
	}
}

//================= ObjectWalk ==================

template <class T, class Size>
void StatQuadTreeCached<T, Size>::ObjectWalk::clear()
{
	delete m_leaf;
	m_leaf = NULL;
	for (typename vector<Frame>::reverse_iterator iframe = m_path.rbegin(); iframe != m_path.rend(); ++iframe)
		delete iframe->qr;
	m_path.clear();
}

template <class T, class Size>
bool StatQuadTreeCached<T, Size>::ObjectWalk::begin(const Rectangles &scope, const DiagonalBand &band)
{
	if (scope.size() > numeric_limits<uint32_t>::max())
		TGLError< StatQuadTreeCached<T, Size> >("Too many 2D scope intervals: %zu", scope.size());

	clear();
	m_scope = scope;
	m_band = band;
	m_use_band = band.is_non_empty_area();

	vector<Cell> cells;

	// a point is held by one leaf
	if (!m_parent->empty() && !std::is_base_of<Point, T>::value) {
		Rectangle last_arena(0, 0, 0, 0);

		start(cells, true);
		while (next_leaf()) {
			const Leaf *leaf = (const Leaf *)m_leaf->quad();
			const Obj *objs = m_parent->get_objs(m_leaf->quad());

			for (unsigned i = 0; i < leaf->num_objs; ++i) {
				const Rectangle obj = rect_of(objs[i].obj);
				if (!obj.is_inside(leaf->arena) && in_region(obj, m_leaf_scope, m_idx.size()) && !is_first(obj))
					find_first_leaf(obj, cells, last_arena);
			}
		}
		sort(cells.begin(), cells.end());
		cells.erase(unique(cells.begin(), cells.end()), cells.end());
	}

	start(cells, false);
	return next();
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::ObjectWalk::start(vector<Cell> &cells, bool edges)
{
	m_edges = edges;
	m_cells.swap(cells);
	m_idx.resize(m_scope.size());
	for (size_t i = 0; i < m_idx.size(); ++i)
		m_idx[i] = (uint32_t)i;
	m_at_root = !m_parent->empty();
	m_cur_obj_idx = -1;
}

// Whether a cell of arena lies in the region. [idx_begin, idx_end): the rectangles of the scope to look at.
template <class T, class Size>
bool StatQuadTreeCached<T, Size>::ObjectWalk::in_region(const Rectangle &arena, size_t idx_begin, size_t idx_end) const
{
	for (size_t i = idx_begin; i < idx_end; ++i) {
		const Rectangle r = arena.intersect(m_scope[m_idx[i]]);
		if (r.is_non_empty_area() && (!m_use_band || m_band.do_intersect(r)))
			return true;
	}
	return false;
}

// Whether the cells of arena and their neighbours in the arena of the tree all lie in one rectangle of the scope and in the band
template <class T, class Size>
bool StatQuadTreeCached<T, Size>::ObjectWalk::is_inner(const Rectangle &arena, size_t idx_begin, size_t idx_end) const
{
	const Rectangle r = Rectangle(arena.x1 - 1, arena.y1 - 1, arena.x2 + 1, arena.y2 + 1).intersect(m_parent->get_arena());

	if (m_use_band && !m_band.do_contain(r))
		return false;
	for (size_t i = idx_begin; i < idx_end; ++i) {
		if (r.is_inside(m_scope[m_idx[i]]))
			return true;
	}
	return false;
}

template <class T, class Size>
bool StatQuadTreeCached<T, Size>::ObjectWalk::to_visit(const Rectangle &arena, const Frame &parent) const
{
	if (parent.inside >= 0 && parent.in_band && !m_edges)
		return true;
	if (in_region(arena, parent.idx_begin, parent.idx_end))
		return !m_edges || !is_inner(arena, parent.idx_begin, parent.idx_end);
	for (size_t i = parent.cells_begin; i < parent.cells_end; ++i) {
		const Cell &cell = m_cells[i];
		if (cell.x >= arena.x1 && cell.x < arena.x2 && cell.y >= arena.y1 && cell.y < arena.y2)
			return true;
	}
	return false;
}

// Retrieves quad iquad of a node of a chunk
template <class T, class Size>
typename StatQuadTreeCached<T, Size>::QuadRetriever *StatQuadTreeCached<T, Size>::ObjectWalk::retrieve(const Chunk &chunk, const Node *node, int iquad) const
{
	std::unique_ptr<QuadRetriever> qr(new QuadRetriever(m_parent, chunk, node->kid_ptr[iquad]));

	if (!(qr->quad()->arena == quad_arena(node->arena, iquad)))
		TGLError< StatQuadTreeCached<T, Size> >("Invalid format of file %s: a quad that does not split the arena of its node at the middle",
												m_parent->m_bfile->file_name().c_str());
	return qr.release();
}

// Makes a quad (the root for parent NULL) the current leaf or the last frame of the path, and owns its retriever.
// Returns true for a leaf that holds objects.
template <class T, class Size>
bool StatQuadTreeCached<T, Size>::ObjectWalk::visit(QuadRetriever *_qr, const Frame *parent)
{
	std::unique_ptr<QuadRetriever> qr(_qr);
	const Rectangle &arena = qr->quad()->arena;

	// the rectangles of the scope and the cells of the leaves to visit that lie in the arena
	size_t idx_begin = 0, idx_end = m_idx.size(), cells_begin = 0, cells_end = m_cells.size();
	int64_t inside = parent ? parent->inside : -1;
	bool in_band = parent ? parent->in_band : !m_use_band;

	if (!in_band)
		in_band = m_band.do_contain(arena);
	if (parent) {
		idx_begin = m_idx.size();
		cells_begin = m_cells.size();
		for (size_t i = parent->idx_begin; i < parent->idx_end; ++i) {
			const uint32_t idx = m_idx[i];
			if (arena.do_intersect(m_scope[idx]))
				m_idx.push_back(idx);
		}
		idx_end = m_idx.size();
		for (size_t i = parent->cells_begin; i < parent->cells_end; ++i) {
			const Cell cell = m_cells[i];
			if (cell.x >= arena.x1 && cell.x < arena.x2 && cell.y >= arena.y1 && cell.y < arena.y2)
				m_cells.push_back(cell);
		}
		cells_end = m_cells.size();
	}
	if (inside < 0 && idx_end - idx_begin == 1 && arena.is_inside(m_scope[m_idx[idx_begin]]))
		inside = m_idx[idx_begin];

	if (qr->quad()->is_leaf) {
		if (!((const Leaf *)qr->quad())->num_objs)
			return false;
		m_leaf = qr.release();
		m_leaf_scope = idx_begin;
		m_leaf_inside = inside;
		m_leaf_in_band = in_band;
		m_leaf_checked = false;
		m_cur_obj_idx = -1;
		return true;
	}

	Frame frame = { qr.get(), idx_begin, idx_end, cells_begin, cells_end, inside, in_band, 0, -1 };
	for (int iquad = 0; iquad < NUM_QUADS; ++iquad) {
		if (to_visit(quad_arena(arena, iquad), frame))
			frame.kids |= 1u << iquad;
	}
	m_path.push_back(frame);
	qr.release();
	return false;
}

// Moves to the next leaf that holds objects; false if none is left
template <class T, class Size>
bool StatQuadTreeCached<T, Size>::ObjectWalk::next_leaf()
{
	delete m_leaf;
	m_leaf = NULL;

	if (m_at_root) {
		m_at_root = false;
		if (!in_region(m_parent->get_arena(), 0, m_idx.size()))
			return false;
		if (visit(new QuadRetriever(m_parent, m_parent->m_root_chunk, m_parent->m_root_chunk.fpos), NULL))
			return true;
	}

	while (!m_path.empty()) {
		Frame &frame = m_path.back();

		m_idx.resize(frame.idx_end);
		m_cells.resize(frame.cells_end);
		if (++frame.quad == NUM_QUADS) {
			delete frame.qr;
			m_path.pop_back();
			continue;
		}
		if (!(frame.kids >> frame.quad & 1))
			continue;

		const Frame parent = frame;     // visit() can move the frames
		if (visit(retrieve(parent.qr->chunk(), parent.node(), parent.quad), &parent))
			return true;
	}
	return false;
}

template <class T, class Size>
bool StatQuadTreeCached<T, Size>::ObjectWalk::next()
{
	while (1) {
		if (m_leaf) {
			const Leaf *leaf = (const Leaf *)m_leaf->quad();
			const Obj *objs = m_parent->get_objs(m_leaf->quad());

			while ((unsigned)++m_cur_obj_idx < leaf->num_objs) {
				const T &obj = objs[m_cur_obj_idx].obj;
				if (obj.is_inside(leaf->arena) || is_first(rect_of(obj)))
					return true;
			}
		}
		if (!next_leaf())
			return false;
	}
}

// Whether the current leaf is the first one that holds obj, an object of it
template <class T, class Size>
bool StatQuadTreeCached<T, Size>::ObjectWalk::is_first(const Rectangle &obj) const
{
	for (size_t i = m_path.size(); i-- > 0;) {
		const Frame &frame = m_path[i];
		for (int iquad = 0; iquad < frame.quad; ++iquad) {
			if (quad_arena(frame.node()->arena, iquad).do_intersect(obj))
				return false;
		}
	}
	return true;
}

// Adds a cell of the first leaf that holds obj, an object of the current leaf, to cells, unless the leaf intersects the
// region: the walk visits it then. last_arena: the arena of the last leaf found.
template <class T, class Size>
void StatQuadTreeCached<T, Size>::ObjectWalk::find_first_leaf(const Rectangle &obj, vector<Cell> &cells, Rectangle &last_arena) const
{
	for (typename vector<Frame>::const_iterator iframe = m_path.begin(); iframe != m_path.end(); ++iframe) {
		for (int iquad = 0; iquad < iframe->quad; ++iquad) {
			if (!quad_arena(iframe->node()->arena, iquad).do_intersect(obj))
				continue;

			// the chunks on the way down stay in memory while their retrievers live
			vector< std::unique_ptr<QuadRetriever> > qrs;
			const QuadRetriever *qr = iframe->qr;

			while (1) {
				qrs.emplace_back(retrieve(qr->chunk(), (const Node *)qr->quad(), iquad));
				qr = qrs.back().get();

				const Rectangle &arena = qr->quad()->arena;

				if (qr->quad()->is_leaf) {
					if (arena == last_arena)
						return;
					last_arena = arena;
					if (!in_region(arena, iframe->idx_begin, iframe->idx_end))
						cells.push_back(Cell{arena.x1, arena.y1});
					return;
				}
				iquad = 0;
				while (iquad < NUM_QUADS && !quad_arena(arena, iquad).do_intersect(obj))
					++iquad;
				if (iquad == NUM_QUADS)
					return;     // not a tree a writer builds
			}
		}
	}
}

template <class T, class Size>
bool StatQuadTreeCached<T, Size>::ObjectWalk::is_alone()
{
	const Leaf *leaf = (const Leaf *)m_leaf->quad();
	const Obj *objs = m_parent->get_objs(m_leaf->quad());

	if (!m_leaf_checked) {
		m_leaf_checked = true;
		m_leaf_disjoint = leaves_objs_disjoint(objs, leaf->num_objs);
	}
	return m_leaf_disjoint && objs[m_cur_obj_idx].obj.is_inside(leaf->arena);
}

//================= DensityIterator ==================

template <class T, class Size>
void StatQuadTreeCached<T, Size>::DensityIterator::clear_stack()
{
	for (typename CallStack::reverse_iterator icall = m_call_stack.rbegin(); icall != m_call_stack.rend(); ++icall)
		delete *icall;
}

template <class T, class Size>
bool StatQuadTreeCached<T, Size>::DensityIterator::begin()
{
	clear_stack();
	m_call_stack.push_back(new QuadRetriever(m_parent, m_parent->m_root_chunk, m_parent->m_root_chunk.fpos));

	if (m_call_stack.back()->quad()->is_leaf)
		return true;

	return next();
}

template <class T, class Size>
bool StatQuadTreeCached<T, Size>::DensityIterator::next()
{
	int64_t last_quad_ptr = 0;

	while (1) {
		if (m_call_stack.empty())
			return false;

		QuadRetriever *qr = m_call_stack.back();

		if (qr->quad()->is_leaf) {
			last_quad_ptr = qr->quad_ptr();
			delete qr;
			m_call_stack.pop_back();
			continue;
		}

		Node *node = (Node *)qr->quad();

		// tracing up the tree
		if (last_quad_ptr) {
			// all the quads had been explored => go back
			if (last_quad_ptr == node->kid_ptr[NUM_QUADS - 1]) {
				last_quad_ptr = qr->quad_ptr();
				delete qr;
				m_call_stack.pop_back();
				continue;
			}

			for (int iquad = 0; iquad < NUM_QUADS - 1; ++iquad) {
				if (last_quad_ptr == node->kid_ptr[iquad]) {
					// trace down the next kid
					m_call_stack.push_back(new QuadRetriever(m_parent, qr->chunk(), node->kid_ptr[iquad + 1]));
					if (m_call_stack.back()->quad()->is_leaf)
						return true;

					last_quad_ptr = 0;
					break;
				}
			}
		} else {     // trace down the first kid
			m_call_stack.push_back(new QuadRetriever(m_parent, qr->chunk(), node->kid_ptr[0]));
			if (m_call_stack.back()->quad()->is_leaf)
				return true;
		}
	}
}

//================= StatQuadTreeCached ==================

template <class T, class Size>
void StatQuadTreeCached<T, Size>::init(int64_t chunk_size, int64_t max_num_chunks)
{
	m_chunk_size = chunk_size;
	m_max_num_chunks = max_num_chunks;
	clear();
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::serialize(BufferedFile &file, const StatQuadTree<T, Size> &qtree)
{
	m_num_objs = qtree.get_num_objs();
	file.write(&m_num_objs, sizeof(m_num_objs));

	if (m_num_objs) {
		int64_t tree_start_fpos = file.tell();
		int64_t root_chunk_start_fpos = 0;
		vector<int64_t> serialized_nodes_fpos(qtree.m_nodes.size(), 0);

		file.write(&root_chunk_start_fpos, sizeof(root_chunk_start_fpos)); // write a placeholder for the file position of the root chunk
		analyze_n_serialize_subtree(file, qtree, qtree.m_nodes.front(), serialized_nodes_fpos);

		int64_t cur_fpos = file.tell();
		file.seek(tree_start_fpos, SEEK_SET);
		root_chunk_start_fpos = serialized_nodes_fpos.front();
		file.write(&root_chunk_start_fpos, sizeof(root_chunk_start_fpos));
		file.seek(cur_fpos, SEEK_SET);
	}

	if (file.error())
		TGLError< StatQuadTreeCached<T, Size> >("Writing file %s: %s", file.file_name().c_str(), strerror(errno));
}

template <class T, class Size>
int64_t StatQuadTreeCached<T, Size>::serialize_as_chunk(BufferedFile &file, const StatQuadTree<T, Size> &qtree, vector<Size> &local2global_id)
{
	vector<int64_t> serialized_nodes_fpos(qtree.m_nodes.size(), 0);

	m_local2global_id = &local2global_id;
	analyze_n_serialize_subtree(file, qtree, qtree.m_nodes.front(), serialized_nodes_fpos);
	m_local2global_id = NULL;
	return serialized_nodes_fpos.front();
}

template <class T, class Size>
int64_t StatQuadTreeCached<T, Size>::analyze_n_serialize_subtree(BufferedFile &file, const StatQuadTree<T, Size> &qtree, const typename StatQuadTree<T, Size>::Node &node, vector<int64_t> &chunks_fpos)
{
	int64_t size = 0;

	if (node.is_leaf)
		size = sizeof(Leaf) + (node.leaf.obj_ptr_end_idx - node.leaf.obj_ptr_start_idx) * sizeof(Obj);
	else {
		for (int iquad = 0; iquad < NUM_QUADS; iquad++) {
			unsigned quad_idx = node.node.kid_idx[iquad];
			int64_t subtree_size = analyze_n_serialize_subtree(file, qtree, qtree.m_nodes[quad_idx], chunks_fpos);

			if (subtree_size)
				size += subtree_size;
		}
		size += sizeof(Node);
	}

	if ((m_chunk_size && size > m_chunk_size) || &node == &qtree.m_nodes.front()) {
		int64_t chunk_start_fpos = file.tell();
		int64_t top_node_offset = 0;

		size += sizeof(size) + sizeof(top_node_offset);
		file.write(&size, sizeof(size));                       // write the chunk size
		file.write(&top_node_offset, sizeof(top_node_offset)); // write a placeholder for a top node file position

		top_node_offset = serialize_subtree(file, qtree, node, chunks_fpos, chunk_start_fpos);

		int64_t cur_fpos = file.tell();
		file.seek(chunk_start_fpos + sizeof(size), SEEK_SET);
		file.write(&top_node_offset, sizeof(top_node_offset));
		file.seek(cur_fpos, SEEK_SET);

		chunks_fpos[&node - &qtree.m_nodes.front()] = chunk_start_fpos;
		return 0;
	}

	return size;
}

template <class T, class Size>
int64_t StatQuadTreeCached<T, Size>::serialize_subtree(BufferedFile &file, const StatQuadTree<T, Size> &qtree, const typename StatQuadTree<T, Size>::Node &node, vector<int64_t> &chunks_fpos, int64_t chunk_start_fpos)
{
	int64_t top_node_fpos;

	if (node.is_leaf) {
		Leaf new_leaf;
		memset(static_cast<void *>(&new_leaf), 0, sizeof(new_leaf));  // padding too: it is written to the file

		new_leaf.is_leaf = true;
		new_leaf.stat = node.stat;
		new_leaf.arena = node.arena;
		new_leaf.num_objs = node.leaf.obj_ptr_end_idx - node.leaf.obj_ptr_start_idx;
		top_node_fpos = file.tell();
		file.write(&new_leaf, sizeof(new_leaf));

		for (uint64_t iobj_ptr = node.leaf.obj_ptr_start_idx; iobj_ptr < node.leaf.obj_ptr_end_idx; ++iobj_ptr) {
			Size obj_ptr = qtree.m_obj_ptrs[iobj_ptr];
			Size id = m_local2global_id ? (*m_local2global_id)[obj_ptr] : obj_ptr;

			// Obj is a structure. It's members might be padded.
			// Therefore writing each of the structure members separately might not give the same result as writing the whole structure as a bulk.
			// If this happens get_objs() will incorrectly make the casting to Obj *, and which might result in memory corruption.
			// Therefore we create an instance of Obj, fill its members and write the structure as a bulk.
			//
			// Since the structure is written as a bulk, its padding ends up in the file as well and must therefore
			// be defined. T takes care of the padding that follows its own value member (see Rectangle_val in
			// StatQuadTree.h); the assertion below verifies that placing "id" in front of T does not add any more.
			static_assert(sizeof(Obj) == sizeof(Size) + sizeof(T), "Obj must not introduce padding of its own");
			Obj obj(id, qtree.m_objs[obj_ptr]);
			file.write(&obj, sizeof(obj));
		}
	} else {
		Node new_node;
		memset(static_cast<void *>(&new_node), 0, sizeof(new_node));  // padding too: it is written to the file

		new_node.is_leaf = false;
		new_node.stat = node.stat;
		new_node.arena = node.arena;

		for (int iquad = 0; iquad < NUM_QUADS; iquad++) {
			unsigned quad_idx = node.node.kid_idx[iquad];

			new_node.kid_ptr[iquad] = -chunks_fpos[quad_idx]; // file position is negative to distinguish it from memory offset

			if (!new_node.kid_ptr[iquad]) // quad does not point to another chunk => write the quad
				// that will be the memory offset relative to the beginning of chunk
				new_node.kid_ptr[iquad] = serialize_subtree(file, qtree, qtree.m_nodes[quad_idx], chunks_fpos, chunk_start_fpos);
		}

		top_node_fpos = file.tell();
		file.write(&new_node, sizeof(new_node));
	}
	return top_node_fpos - chunk_start_fpos;
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::unserialize(BufferedFile &file)
{
	clear();
	m_bfile = &file;

	if (file.read(&m_num_objs, sizeof(m_num_objs)) != sizeof(m_num_objs)) {
		if (m_bfile->error())
			TGLError< StatQuadTreeCached<T, Size> >("Reading file %s: %s", m_bfile->file_name().c_str(), strerror(errno));
		TGLError< StatQuadTreeCached<T, Size> >("Invalid format of file %s", m_bfile->file_name().c_str());
	}

	if (m_num_objs) {
		int64_t root_chunk_start_fpos;

		if (file.read(&root_chunk_start_fpos, sizeof(root_chunk_start_fpos)) != sizeof(root_chunk_start_fpos)) {
			if (m_bfile->error())
				TGLError< StatQuadTreeCached<T, Size> >("Reading file %s: %s", m_bfile->file_name().c_str(), strerror(errno));
			TGLError< StatQuadTreeCached<T, Size> >("Invalid format of file %s", m_bfile->file_name().c_str());
		}

		m_root_chunk = get_chunk(-root_chunk_start_fpos);
		m_stacked_chunks_fpos.push_back(m_root_chunk.fpos); // never let the root chunk to be unloaded from LRU list
	}
}

template <class T, class Size>
const typename StatQuadTreeCached<T, Size>::Chunk &StatQuadTreeCached<T, Size>::get_chunk(int64_t fpos)
{
	typename Fpos2ichunk::iterator ifpos2ichunk = m_fpos2ichunk.find(fpos);

	if (ifpos2ichunk != m_fpos2ichunk.end()) {
		typename Chunks::iterator ichunk = ifpos2ichunk->second;
		// the chunk becomes the most recently used one: its list node moves to the front, and stays valid
		if (ichunk != m_chunks.begin())
			m_chunks.splice(m_chunks.begin(), m_chunks, ichunk);
		return *ichunk;
	}

	release_lru_chunk();

	int64_t size;
	Chunk chunk;

	// The tree of a file that was cut short points past its end. A failed seek leaves the position where it was, and
	// the read would take another chunk for this one.
	// chunk fpos is always a negative number to distinguish it from memory offset; base_offset shifts into concatenated track.dat
	if (fpos >= 0 || m_bfile->seek(-fpos + m_base_offset, SEEK_SET))
		corrupt_file();

	if (m_bfile->read(&size, sizeof(size)) != sizeof(size)) {
		if (m_bfile->error())
			TGLError< StatQuadTreeCached<T, Size> >("Reading file %s: %s", m_bfile->file_name().c_str(), strerror(errno));
		corrupt_file();
	}

	// A chunk holds at least its size, the offset of its top node and that node, all of it before the end of the
	// file: reject a corrupt size before allocating
	if (size < (int64_t)(2 * sizeof(int64_t) + sizeof(NodeBase)) || size > m_bfile->file_size() - (m_bfile->tell() - (int64_t)sizeof(size)))
		TGLError< StatQuadTreeCached<T, Size> >("Invalid chunk size in file %s: it is truncated or corrupt", m_bfile->file_name().c_str());

	std::unique_ptr<char[]> mem(new char[size]);
	*(int64_t *)mem.get() = size;
	if (m_bfile->read(mem.get() + sizeof(size), size - sizeof(size)) != size - sizeof(size)) {
		if (m_bfile->error())
			TGLError< StatQuadTreeCached<T, Size> >("Reading file %s: %s", m_bfile->file_name().c_str(), strerror(errno));
		corrupt_file();
	}

	int64_t top_node_offset = *(int64_t *)(mem.get() + sizeof(size));
	chunk.mem = mem.get();
	if (!holds_node(chunk, top_node_offset))
		corrupt_file();
	mem.release();
	chunk.top_node = (NodeBase *)(chunk.mem + top_node_offset);
	chunk.fpos = fpos;

	return cache_chunk(chunk);
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::corrupt_file() const
{
	TGLError< StatQuadTreeCached<T, Size> >("Truncated or corrupt 2D track file %s", m_bfile->file_name().c_str());
}

template <class T, class Size>
bool StatQuadTreeCached<T, Size>::holds_node(const Chunk &chunk, int64_t offset)
{
	const int64_t size = *(int64_t *)chunk.mem;   // the chunk starts with its size

	if (offset < (int64_t)(2 * sizeof(int64_t)) || offset > size - (int64_t)sizeof(NodeBase))
		return false;

	const NodeBase *node = (const NodeBase *)(chunk.mem + offset);
	const int64_t left = size - offset;
	if (!node->is_leaf)
		return left >= (int64_t)sizeof(Node);
	return left >= (int64_t)sizeof(Leaf) && ((const Leaf *)node)->num_objs <= (left - sizeof(Leaf)) / sizeof(Obj);
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::release_lru_chunk()
{
	// release least recenetly used chunk if needed
	if (m_max_num_chunks && m_num_chunks >= m_max_num_chunks) {
		for (typename Chunks::reverse_iterator ichunk = m_chunks.rbegin(); ichunk != m_chunks.rend(); ++ichunk) {
			// never remove chunks that are currently in the calling stack
			if (find(m_stacked_chunks_fpos.begin(), m_stacked_chunks_fpos.end(), ichunk->fpos) == m_stacked_chunks_fpos.end()) {
				m_fpos2ichunk.erase(ichunk->fpos);
				delete []ichunk->mem;
				m_chunks.erase((++ichunk).base());
				--m_num_chunks;
				return;
			}
		}
	}
}

template <class T, class Size>
typename StatQuadTreeCached<T, Size>::Chunk &StatQuadTreeCached<T, Size>::cache_chunk(const StatQuadTreeCached<T, Size>::Chunk &chunk)
{
	m_chunks.push_front(chunk);
	++m_num_chunks;
	m_fpos2ichunk[chunk.fpos] = m_chunks.begin();
	return m_chunks.front();
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::clear()
{
	clear_stat_path();

	// don't delete m_bfile, we're not the owner of the pointer
	m_bfile = NULL;

	m_fpos2ichunk.clear();
	for (typename Chunks::iterator ichunk = m_chunks.begin(); ichunk != m_chunks.end(); ++ichunk)
		delete []ichunk->mem;
	m_chunks.clear();
	m_num_chunks = 0;
	m_stacked_chunks_fpos.clear();
	m_root_chunk = Chunk();
	m_num_objs = 0;
	m_local2global_id = NULL;
}


template <class T, class Size>
bool StatQuadTreeCached<T, Size>::do_intersect(const Rectangle &rect)
{
	if (empty())
		return false;

	return do_intersect(m_root_chunk, m_root_chunk.top_node, rect);
}

template <class T, class Size>
bool StatQuadTreeCached<T, Size>::do_intersect(const Chunk &chunk, const NodeBase *node_base, const Rectangle &rect)
{
	if (node_base->is_leaf) {
		Leaf *leaf = (Leaf *)node_base;
		// objects start right after num_objs member (yeah, the arithmetics is quite ugly, I know...)
		Obj *objs = get_objs(leaf);

		for (unsigned i = 0; i < leaf->num_objs; ++i) {
			const T &obj = objs[i].obj;
			if (obj.do_intersect(rect))
				return true;
		}
	} else {
		Node *node = (Node *)node_base;
		for (int iquad = 0; iquad < NUM_QUADS; ++iquad) {
			QuadRetriever qr(this, chunk, node->kid_ptr[iquad]);
			if (qr.quad()->stat.occupied_area > 0 && qr.quad()->arena.do_intersect(rect)) {
				if (qr.quad()->arena.is_inside(rect))
					return true;
				if (do_intersect(qr.chunk(), qr.quad(), rect))
					return true;
			}
		}
	}
	return false;
}

template <class T, class Size>
Rectangle StatQuadTreeCached<T, Size>::objects_box(const Rectangle &rect)
{
	Rectangle box(rect);

	if (!empty())
		objects_box(m_root_chunk, m_root_chunk.top_node, rect, box);
	return box;
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::objects_box(const Chunk &chunk, const NodeBase *node_base, const Rectangle &rect, Rectangle &box)
{
	const Rectangle &arena = node_base->arena;

	// An object that crosses, say, the right edge of rect has a cell in the last column of rect. The leaf that holds
	// that cell reaches the right edge, and so do its ancestors. A quad that stays off all the edges of rect leads only
	// to objects that are inside rect or are met in other quads as well: there is no need to trace it.
	if (!arena.do_intersect(rect) || (arena.x1 > rect.x1 && arena.y1 > rect.y1 && arena.x2 < rect.x2 && arena.y2 < rect.y2))
		return;

	if (node_base->is_leaf) {
		Leaf *leaf = (Leaf *)node_base;
		Obj *objs = get_objs(leaf);

		for (unsigned i = 0; i < leaf->num_objs; ++i) {
			const T &obj = objs[i].obj;
			if (obj.do_intersect(rect)) {
				box.x1 = min(box.x1, obj.get_x1());
				box.y1 = min(box.y1, obj.get_y1());
				box.x2 = max(box.x2, obj.get_x2());
				box.y2 = max(box.y2, obj.get_y2());
			}
		}
	} else {
		Node *node = (Node *)node_base;
		for (int iquad = 0; iquad < NUM_QUADS; ++iquad) {
			QuadRetriever qr(this, chunk, node->kid_ptr[iquad]);
			objects_box(qr.chunk(), qr.quad(), rect, box);
		}
	}
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::get_stat(const Rectangle &rect, Stat &stat, int64_t &nan_area)
{
	stat.reset();
	nan_area = 0;

	if (!empty()) {
		const QuadRetriever &qr = stat_start(rect);

		if (m_stat_path.size() == 1)
			get_stat(m_root_chunk, m_root_chunk.top_node, rect, stat, nan_area);
		else if (qr.quad()->arena.do_intersect(rect))
			get_quad_stat(qr, rect, stat, nan_area);
	}

	if (stat.occupied_area == nan_area)
		stat.weighted_sum = stat.min_val = stat.max_val = numeric_limits<double>::quiet_NaN();
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::get_stat(const Rectangle &rect, const DiagonalBand &band, Stat &stat, int64_t &nan_area)
{
	stat.reset();
	nan_area = 0;

	if (!empty()) {
		const QuadRetriever &qr = stat_start(rect);

		if (m_stat_path.size() == 1)
			get_stat(m_root_chunk, m_root_chunk.top_node, rect, band, stat, nan_area);
		else if (qr.quad()->arena.do_intersect(rect)) {
			// Every node above the start holds rect in one quad and is not inside it: it passes rect on as it is,
			// without the band once the band contains rect, and drops it if the band does not intersect it
			if (band.do_contain(rect))
				get_quad_stat(qr, rect, stat, nan_area);
			else if (band.do_intersect(rect))
				get_quad_stat(qr, rect, band, stat, nan_area);
		}
	}

	if (stat.occupied_area == nan_area)
		stat.weighted_sum = stat.min_val = stat.max_val = numeric_limits<double>::quiet_NaN();
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::get_stat(const Chunk &chunk, const NodeBase *node_base, const Rectangle &rect, Stat &stat, int64_t &nan_area)
{
	if (node_base->is_leaf) {
		Leaf *leaf = (Leaf *)node_base;
		// objects start right after num_objs member (yeah, the arithmetics is quite ugly, I know...)
		Obj *objs = get_objs(leaf);

		for (unsigned i = 0; i < leaf->num_objs; ++i) {
			const T &obj = objs[i].obj;
			Rectangle intersection = obj.intersect(rect, leaf->arena);
			if (intersection.is_non_empty_area())
				update_stat(obj, stat, intersection, nan_area);
		}
	} else {
		Node *node = (Node *)node_base;
		for (int iquad = 0; iquad < NUM_QUADS; ++iquad) {
			QuadRetriever qr(this, chunk, node->kid_ptr[iquad]);
			if (qr.quad()->arena.do_intersect(rect))
				get_quad_stat(qr, rect, stat, nan_area);
		}
	}
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::get_quad_stat(const QuadRetriever &qr, const Rectangle &rect, Stat &stat, int64_t &nan_area)
{
	// A node's stored statistics count all its objects. One NaN value makes the weighted sum NaN and
	// min / max whatever the objects added after it gave, so such a node is read object by object.
	if (qr.quad()->arena.is_inside(rect) && !std::isnan(qr.quad()->stat.weighted_sum)) {
		if (qr.quad()->stat.occupied_area)
			update_stat(qr.quad(), stat);
	} else
		get_stat(qr.chunk(), qr.quad(), rect, stat, nan_area);
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::clear_stat_path()
{
	for (typename vector<QuadRetriever *>::reverse_iterator iqr = m_stat_path.rbegin(); iqr != m_stat_path.rend(); ++iqr)
		delete *iqr;
	m_stat_path.clear();
}

template <class T, class Size>
const typename StatQuadTreeCached<T, Size>::QuadRetriever &StatQuadTreeCached<T, Size>::stat_start(const Rectangle &rect)
{
	if (m_stat_path.empty())
		m_stat_path.push_back(new QuadRetriever(this, m_root_chunk, m_root_chunk.fpos));

	// up to a quad that contains rect
	while (m_stat_path.size() > 1 && !rect.is_inside(m_stat_path.back()->quad()->arena)) {
		delete m_stat_path.back();
		m_stat_path.pop_back();
	}

	// down while a quad contains rect; the root is the start also when it does not
	while (!m_stat_path.back()->quad()->is_leaf && rect.is_inside(m_stat_path.back()->quad()->arena)) {
		const QuadRetriever *qr = m_stat_path.back();
		const Node *node = (const Node *)qr->quad();
		int iquad = 0;

		// the arena of a quad is computed, not read: the quad can be in a chunk that the query does not need
		while (iquad < NUM_QUADS && !rect.is_inside(quad_arena(node->arena, iquad)))
			++iquad;
		if (iquad == NUM_QUADS)
			break;

		std::unique_ptr<QuadRetriever> kid(new QuadRetriever(this, qr->chunk(), node->kid_ptr[iquad]));
		if (!rect.is_inside(kid->quad()->arena))
			break;     // not a tree a writer builds: the start stays at the node
		m_stat_path.push_back(kid.get());
		kid.release();
	}
	return *m_stat_path.back();
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::get_stat(const Chunk &chunk, const NodeBase *node_base, const Rectangle &rect, const DiagonalBand &band, Stat &stat, int64_t &nan_area)
{
	if (node_base->is_leaf) {
		Leaf *leaf = (Leaf *)node_base;
		// objects start right after num_objs member (yeah, the arithmetics is quite ugly, I know...)
		Obj *objs = get_objs(leaf);

		for (unsigned i = 0; i < leaf->num_objs; ++i) {
			const T &obj = objs[i].obj;
			Rectangle intersection = obj.intersect(rect, leaf->arena);
			if (intersection.is_non_empty_area()) {
				if (band.do_contain(intersection))
					update_stat(obj, stat, intersection, nan_area);
				else if (band.do_intersect(intersection)) {
					band.shrink2intersected(intersection);
					update_stat(obj, stat, intersection, band, nan_area);
				}
			}
		}
	} else {
		Node *node = (Node *)node_base;
		for (int iquad = 0; iquad < NUM_QUADS; ++iquad) {
			QuadRetriever qr(this, chunk, node->kid_ptr[iquad]);
			if (qr.quad()->arena.do_intersect(rect))
				get_quad_stat(qr, rect, band, stat, nan_area);
		}
	}
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::get_quad_stat(const QuadRetriever &qr, const Rectangle &rect, const DiagonalBand &band, Stat &stat, int64_t &nan_area)
{
	if (qr.quad()->arena.is_inside(rect)) {
		if (band.do_contain(qr.quad()->arena)) {
			if (std::isnan(qr.quad()->stat.weighted_sum))  // see the bandless get_stat()
				get_stat(qr.chunk(), qr.quad(), rect, stat, nan_area);
			else
				update_stat(qr.quad(), stat);
		} else if (band.do_intersect(qr.quad()->arena)) {
			Rectangle r(qr.quad()->arena);
			band.shrink2intersected(r);
			get_stat(qr.chunk(), qr.quad(), r, band, stat, nan_area);
		}
	} else {
		Rectangle intersection = qr.quad()->arena.intersect(rect);
		if (band.do_contain(intersection))
			get_stat(qr.chunk(), qr.quad(), rect, stat, nan_area);
		else if (band.do_intersect(intersection)) {
			Rectangle r(qr.quad()->arena);
			band.shrink2intersected(r);
			get_stat(qr.chunk(), qr.quad(), intersection, band, stat, nan_area);
		}
	}
}

template <class T, class Size>
template <class Enter, class F>
void StatQuadTreeCached<T, Size>::for_each_piece(const Enter &enter, const F &f)
{
	if (!empty())
		for_each_piece(m_root_chunk, m_root_chunk.top_node, enter, f);
}

template <class T, class Size>
template <class Enter, class F>
void StatQuadTreeCached<T, Size>::for_each_piece(const Chunk &chunk, NodeBase *node_base, const Enter &enter, const F &f)
{
	if (!enter(node_base->arena))
		return;

	if (node_base->is_leaf) {
		Leaf *leaf = (Leaf *)node_base;
		Obj *objs = get_objs(leaf);

		for (unsigned i = 0; i < leaf->num_objs; ++i) {
			const T &obj = objs[i].obj;
			Rectangle piece = obj.intersect(leaf->arena);
			if (piece.is_non_empty_area())
				f(piece, obj.v);
		}
	} else {
		Node *node = (Node *)node_base;
		for (int iquad = 0; iquad < NUM_QUADS; ++iquad) {
			QuadRetriever qr(this, chunk, node->kid_ptr[iquad]);
			for_each_piece(qr.chunk(), qr.quad(), enter, f);
		}
	}
}

template <class T, class Size>
template <class F>
void StatQuadTreeCached<T, Size>::for_each_object(const Rectangle &rect, const DiagonalBand *band, const F &f)
{
	unordered_set<Size> visited;   // the visited objects that other leaves hold too

	if (!empty())
		for_each_object(m_root_chunk, m_root_chunk.top_node, rect, band, visited, f);
}

// returns false if f stopped the walk
template <class T, class Size>
template <class F>
bool StatQuadTreeCached<T, Size>::for_each_object(const Chunk &chunk, NodeBase *node_base, const Rectangle &rect, const DiagonalBand *band,
												  unordered_set<Size> &visited, const F &f)
{
	const Rectangle &arena = node_base->arena;

	if (!arena.do_intersect(rect) || (band && !band->do_intersect(arena.intersect(rect))))
		return true;

	if (node_base->is_leaf) {
		Leaf *leaf = (Leaf *)node_base;
		Obj *objs = get_objs(leaf);

		for (unsigned i = 0; i < leaf->num_objs; ++i) {
			const T &obj = objs[i].obj;
			Rectangle piece = obj.intersect(rect);

			if (!piece.is_non_empty_area() || (band && !band->do_intersect(piece)))
				continue;
			// an object that lies inside the arena is stored in this leaf only
			if ((obj.get_x1() < arena.x1 || obj.get_y1() < arena.y1 || obj.get_x2() > arena.x2 || obj.get_y2() > arena.y2) &&
				!visited.insert(objs[i].id).second)
				continue;
			if (!f(obj.v))
				return false;
		}
	} else {
		Node *node = (Node *)node_base;
		for (int iquad = 0; iquad < NUM_QUADS; ++iquad) {
			QuadRetriever qr(this, chunk, node->kid_ptr[iquad]);
			if (!for_each_object(qr.chunk(), qr.quad(), rect, band, visited, f))
				return false;
		}
	}
	return true;
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::update_stat(const T &obj, Stat &stat, const Rectangle &intersection, int64_t &nan_area) const
{
	update_stat(obj.val(intersection, m_uptr), intersection.area(), stat, nan_area);
}


template <class T, class Size>
void StatQuadTreeCached<T, Size>::update_stat(const T &obj, Stat &stat, const Rectangle &intersection, const DiagonalBand &band, int64_t &nan_area) const
{
	update_stat(obj.val(intersection, band, m_uptr), band.intersected_area(intersection), stat, nan_area);
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::update_stat(double val, int64_t occupied_area, Stat &stat, int64_t &nan_area)
{
	stat.occupied_area += occupied_area;
	if (std::isnan(val)) {
		nan_area += occupied_area;
		return;
	}
	stat.weighted_sum += val * occupied_area;
	stat.min_val = min(val, stat.min_val);
	stat.max_val = max(val, stat.max_val);
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::get_object_stat(double val, const Rectangle &rect, const DiagonalBand *band, Stat &stat, int64_t &nan_area)
{
	stat.reset();
	nan_area = 0;

	// the steps of get_stat() in the leaf, for the one object whose intersection with rect is rect
	if (rect.is_non_empty_area()) {
		if (!band || band->do_contain(rect))
			update_stat(val, rect.area(), stat, nan_area);
		else if (band->do_intersect(rect)) {
			Rectangle intersection(rect);
			band->shrink2intersected(intersection);
			update_stat(val, band->intersected_area(intersection), stat, nan_area);
		}
	}

	if (stat.occupied_area == nan_area)
		stat.weighted_sum = stat.min_val = stat.max_val = numeric_limits<double>::quiet_NaN();
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::update_stat(const NodeBase *node_base, Stat &stat) const
{
	stat.weighted_sum += node_base->stat.weighted_sum;
	stat.min_val = min(node_base->stat.min_val, stat.min_val);
	stat.max_val = max(node_base->stat.max_val, stat.max_val);
	stat.occupied_area += node_base->stat.occupied_area;
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::debug_print_tree()
{
	if (!empty())
		debug_print_tree(m_root_chunk, m_root_chunk.top_node, 0);
	fprintf(stderr, "Objs: %llu\n", m_num_objs);
}

template <class T, class Size>
void StatQuadTreeCached<T, Size>::debug_print_tree(const Chunk &chunk, NodeBase *node_base, unsigned depth)
{
	Rectangle arena;
	fprintf(stderr, "\n%*sArena: %s\n", depth * 2, "", node_base->arena.debug_str());
	fprintf(stderr, "%*sIs leaf?: %d\n", (depth + 1) * 2, "", node_base->is_leaf);
	fprintf(stderr, "%*sArea occupied: %" PRId64 "\n", (depth + 1) * 2, "", node_base->stat.occupied_area);
	fprintf(stderr, "%*sAvg: %g\tMin: %g\tMax: %g\n", (depth + 1) * 2, "", node_base->stat.occupied_area / (double)node_base->stat.weighted_sum, node_base->stat.min_val, node_base->stat.max_val);

	if (node_base->is_leaf) {
		Leaf *leaf = (Leaf *)node_base;
		Obj *objs = get_objs(leaf);

		fprintf(stderr, "%*sKids: %d\n", (depth + 1) * 2, "", leaf->num_objs);
		for (unsigned i = 0; i < leaf->num_objs; ++i) {
			fprintf(stderr, "%*s%s", (depth + 2) * 2, "", objs[i].obj.debug_str());
			fprintf(stderr, "\n");
		}
	} else {
		Node *node = (Node *)node_base;
		for (int iquad = 0; iquad < NUM_QUADS; ++iquad) {
			QuadRetriever qr(this, chunk, node->kid_ptr[iquad]);
			if (iquad == NW)
				fprintf(stderr, "%*sNW node\n", (depth + 1) * 2, "");
			else if (iquad == NE)
				fprintf(stderr, "%*sNE node\n", (depth + 1) * 2, "");
			else if (iquad == SW)
				fprintf(stderr, "%*sSW node\n", (depth + 1) * 2, "");
			else
				fprintf(stderr, "%*sSE node\n", (depth + 1) * 2, "");
			debug_print_tree(qr.chunk(), qr.quad(), depth + 1);
		}
	}
}

#endif /* STATQUADTREECACHED_H_ */
