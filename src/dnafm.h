#ifndef TRACY_DNAFM_H
#define TRACY_DNAFM_H

// Self-contained FM index for DNA, used to anchor Sanger traces in a reference genome.
//
// - Alphabet: only A,C,G,T are searchable. Every maximal run of other bytes (N, IUPAC codes,
//   the '\n' chromosome separators, ...) is collapsed into ONE separator symbol before indexing;
//   a small run table maps hit positions back to offsets in the original text.
//   Patterns containing anything but A,C,G,T have zero hits by definition.
// - BWT: 2 bits/base, interleaved with 64-bit checkpoints (128-byte blocks, 384 bases each).
//   The few rows whose BWT symbol is a separator or the sentinel are kept in a sorted
//   exception list together with their suffix array value.
// - Sampled suffix array: every saRate-th row, 32-bit if the text allows, else 64-bit.
// - Suffix sorting: in-tree SA-IS (induced sorting), 32- or 64-bit indices.
// - The whole index is ONE contiguous little-endian byte image. Building creates the image in
//   memory, save() writes it (unique temporary file + rename), open() maps it read-only: nothing
//   is parsed or copied and concurrent processes share the page cache. An index file must only
//   be replaced by renaming a new file over it, never by overwriting it in place.
// - open() validates the header and the small tables, queries are bounds-checked so that a
//   damaged file cannot cause undefined behaviour (it may yield missing or wrong hits).
//   verify() checks the checksum of the entire image.
//
// Limitations: index files are not portable between little- and big-endian hosts,
// single-threaded in-memory construction (about 6-7 bytes of RAM per base for genomes
// below 4 Gbp, about twice as much above).

#include <cstdint>
#include <cstddef>
#include <cstring>
#include <string>
#include <vector>
#include <limits>
#include <algorithm>
#include <fstream>
#include <cstdio>
#include <random>

#ifndef _WIN32
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#endif

namespace tracy
{

  namespace fmdetail
  {
    // Suffix array by induced sorting (SA-IS, Nong/Zhang/Chan 2009), written after the public-domain
    // (CC0) formulation in the AtCoder Library. s[0..n) holds symbols in [0, upper]; an implicit
    // sentinel smaller than every symbol terminates the text. TInt must be able to hold n.
    template<typename TText, typename TInt>
    inline void
    saIs(TText const& s, std::size_t const n, std::size_t const upper, std::vector<TInt>& sa) {
      const TInt EMPTY = std::numeric_limits<TInt>::max();
      sa.clear();
      if (n == 0) return;
      if (n == 1) { sa.push_back(0); return; }
      if (n == 2) {
	if (s[0] < s[1]) { sa.push_back(0); sa.push_back(1); }
	else { sa.push_back(1); sa.push_back(0); }
	return;
      }

      // ls[i]: suffix i is S-type (smaller than suffix i+1)
      std::vector<bool> ls(n, false);
      for(std::size_t i = n - 1; i-- > 0; ) ls[i] = (s[i] == s[i + 1]) ? ls[i + 1] : (s[i] < s[i + 1]);
      std::vector<TInt> sumL(upper + 2, 0);
      std::vector<TInt> sumS(upper + 2, 0);
      for(std::size_t i = 0; i < n; ++i) {
	if (!ls[i]) ++sumS[s[i]];
	else ++sumL[s[i] + 1];
      }
      for(std::size_t i = 0; i <= upper; ++i) {
	sumS[i] += sumL[i];
	if (i < upper) sumL[i + 1] += sumS[i];
      }

      auto induce = [&](std::vector<TInt> const& lms) {
	sa.assign(n, EMPTY);
	std::vector<TInt> buf(sumS);
	for(std::size_t j = 0; j < lms.size(); ++j) sa[buf[s[lms[j]]]++] = lms[j];
	buf = sumL;
	sa[buf[s[n - 1]]++] = (TInt) (n - 1);
	// The text lookups below are random accesses: prefetch a few iterations ahead
	const std::size_t ahead = 32;
	for(std::size_t i = 0; i < n; ++i) {
	  if (i + ahead < n) { TInt const w = sa[i + ahead]; if ((w != EMPTY) && (w >= 1)) __builtin_prefetch(&s[w - 1]); }
	  TInt v = sa[i];
	  if ((v != EMPTY) && (v >= 1) && (!ls[v - 1])) sa[buf[s[v - 1]]++] = v - 1;
	}
	buf = sumL;
	for(std::size_t i = n; i-- > 0; ) {
	  if (i >= ahead) { TInt const w = sa[i - ahead]; if ((w != EMPTY) && (w >= 1)) __builtin_prefetch(&s[w - 1]); }
	  TInt v = sa[i];
	  if ((v != EMPTY) && (v >= 1) && (ls[v - 1])) sa[--buf[s[v - 1] + 1]] = v - 1;
	}
      };
      auto isLms = [&](std::size_t const i) { return (i > 0) && ls[i] && (!ls[i - 1]); };

      std::size_t m = 0;
      for(std::size_t i = 1; i < n; ++i) if (isLms(i)) ++m;
      std::vector<TInt> lms;
      lms.reserve(m);
      for(std::size_t i = 1; i < n; ++i) if (isLms(i)) lms.push_back((TInt) i);
      induce(lms);
      if (m) {
	// Reuse sa: sorted LMS suffixes go to sa[0, m), names to sa[m + position/2] (LMS positions are never adjacent)
	std::size_t k = 0;
	for(std::size_t i = 0; i < n; ++i) { TInt const v = sa[i]; if (isLms(v)) sa[k++] = v; }
	for(std::size_t i = m; i < n; ++i) sa[i] = EMPTY;
	std::size_t recUpper = 0;
	sa[m + (sa[0] >> 1)] = 0;
	for(std::size_t i = 1; i < m; ++i) {
	  std::size_t a = sa[i - 1];
	  std::size_t b = sa[i];
	  bool same = (s[a] == s[b]);
	  while (same) {
	    ++a;
	    ++b;
	    if ((a == n) || (b == n)) { same = false; break; }
	    bool const ea = isLms(a);
	    bool const eb = isLms(b);
	    if ((s[a] != s[b]) || (ea != eb)) same = false;
	    if (ea || eb) break;
	  }
	  if (!same) ++recUpper;
	  sa[m + (sa[i] >> 1)] = (TInt) recUpper;
	}
	std::vector<TInt>().swap(lms);   // Recomputed after the recursion
	std::vector<TInt> recS;
	recS.reserve(m);
	for(std::size_t i = m; i < n; ++i) if (sa[i] != EMPTY) recS.push_back(sa[i]);
	std::vector<TInt>().swap(sa);   // Release memory during recursion
	std::vector<TInt> recSa;
	saIs(recS, m, recUpper, recSa);
	std::vector<TInt>().swap(recS);
	lms.reserve(m);
	for(std::size_t i = 1; i < n; ++i) if (isLms(i)) lms.push_back((TInt) i);
	for(std::size_t i = 0; i < m; ++i) recSa[i] = lms[recSa[i]];
	std::vector<TInt>().swap(lms);
	induce(recSa);
      }
    }
  }


  class DnaFM {
  public:
    typedef std::vector<uint64_t> THits;

    DnaFM() : _map(NULL), _mapSize(0), _tag(0), _h(NULL), _blocks(NULL), _samples(NULL), _excRow(NULL), _excSa(NULL), _runPos(NULL), _runDelta(NULL) {}
    ~DnaFM() { close(); }
    DnaFM(DnaFM const&) = delete;
    DnaFM& operator=(DnaFM const&) = delete;

    // Build from the text tracy indexes today (upper-case bases, any other byte is a separator).
    // The text is consumed (overwritten and released) to keep peak memory low.
    // force64 selects 64-bit suffix array entries even for short texts (testing only).
    // tag is stored in the index, see tag()
    bool build(std::string& text, uint32_t const saRate = 32, bool const force64 = false, uint64_t const tag = 0) {
      close();
      _tag = tag;
      if (saRate == 0) return false;
      // Collapse every run of non-ACGT bytes into one separator (code 0); A,C,G,T -> 1..4
      uint64_t const origLen = text.size();
      std::vector<uint64_t> runPos;
      std::vector<uint64_t> runDelta;
      uint64_t out = 0;
      uint64_t delta = 0;
      bool inRun = false;
      for(uint64_t i = 0; i < origLen; ++i) {
	uint8_t const c = _code(text[i]);
	if (c < 4) {
	  text[out++] = (char) (c + 1);
	  inRun = false;
	} else if (!inRun) {
	  runPos.push_back(out);
	  runDelta.push_back(delta);
	  text[out++] = 0;
	  inRun = true;
	} else {
	  ++delta;
	  runDelta.back() = delta;
	}
      }
      text.resize(out);
      text.shrink_to_fit();
      if ((!force64) && (out < (uint64_t) std::numeric_limits<uint32_t>::max() - 1)) return _build<uint32_t>(text, origLen, runPos, runDelta, saRate);
      else return _build<uint64_t>(text, origLen, runPos, runDelta, saRate);
    }

    // Identifier of a genome: hash of the ordered sequence lengths, never zero
    static uint64_t lengthsTag(std::vector<uint64_t> const& lens) {
      uint64_t hsh = 0x9E3779B97F4A7C15ULL ^ (uint64_t) lens.size();
      for(std::size_t i = 0; i < lens.size(); ++i) {
	hsh = (hsh ^ lens[i]) * 0x9E3779B97F4A7C15ULL;
	hsh ^= (hsh >> 29);
      }
      return hsh ? hsh : 1;
    }

    // Name of a temporary file next to path that is unique to this call
    static std::string tempName(std::string const& path) {
      static const char hex[] = "0123456789abcdef";
      std::random_device rd;
      uint64_t r = ((uint64_t) rd() << 32) ^ (uint64_t) rd();
      std::string name = path + ".tmp.";
      for(uint32_t i = 0; i < 16; ++i, r >>= 4) name.push_back(hex[r & 15]);
      return name;
    }

    // Write the index image to a file and flush it to disk
    bool write(std::string const& path) const {
      if (_h == NULL) return false;
      FILE* f = std::fopen(path.c_str(), "wb");
      if (f == NULL) return false;
      const uint8_t* p = (const uint8_t*) _h;
      uint64_t left = _h->fileSize;
      bool ok = true;
      while ((ok) && (left)) {
	std::size_t const chunk = (left > ((uint64_t) 1 << 26)) ? ((std::size_t) 1 << 26) : (std::size_t) left;
	if (std::fwrite(p, 1, chunk, f) != chunk) ok = false;
	p += chunk;
	left -= chunk;
      }
      if (std::fflush(f) != 0) ok = false;
#ifndef _WIN32
      if ((ok) && (fsync(fileno(f)) != 0)) ok = false;
#endif
      if (std::fclose(f) != 0) ok = false;
      if (!ok) std::remove(path.c_str());
      return ok;
    }

    // Move a finished temporary file to its final name, replacing an existing file atomically
    static bool commit(std::string const& tmp, std::string const& path) {
#ifdef _WIN32
      std::remove(path.c_str());
#endif
      if (std::rename(tmp.c_str(), path.c_str()) != 0) {
	std::remove(tmp.c_str());
	return false;
      }
      return true;
    }

    // Write the index to a temporary file next to path and rename it, a partial index is never visible
    bool save(std::string const& path) const {
      std::string const tmp = tempName(path);
      return ((write(tmp)) && (commit(tmp, path)));
    }

    // Map an index file read-only. Nothing is parsed or copied.
    bool open(std::string const& path) {
      close();
#ifndef _WIN32
      int fd = ::open(path.c_str(), O_RDONLY);
      if (fd < 0) return false;
      struct stat st;
      if ((fstat(fd, &st) != 0) || ((uint64_t) st.st_size < sizeof(Header))) { ::close(fd); return false; }
      void* p = mmap(NULL, st.st_size, PROT_READ, MAP_SHARED, fd, 0);
      ::close(fd);
      if (p == MAP_FAILED) return false;
      _map = p;
      _mapSize = st.st_size;
      if (!_attach((const uint8_t*) p, _mapSize)) { close(); return false; }
      return true;
#else
      std::ifstream ifile(path.c_str(), std::ios::binary | std::ios::in | std::ios::ate);
      if (!ifile.good()) return false;
      uint64_t const sz = ifile.tellg();
      ifile.seekg(0);
      _own.resize((sz + 7) / 8);
      ifile.read((char*) _own.data(), sz);
      if ((!ifile.good()) || (!_attach((const uint8_t*) _own.data(), sz))) { close(); return false; }
      return true;
#endif
    }

    void close() {
#ifndef _WIN32
      if (_map != NULL) munmap(_map, _mapSize);
#endif
      _map = NULL;
      _mapSize = 0;
      _h = NULL;
      _blocks = NULL;
      _samples = NULL;
      _excRow = NULL;
      _excSa = NULL;
      _runPos = NULL;
      _runDelta = NULL;
      std::vector<uint64_t>().swap(_own);
    }

    bool empty() const { return _h == NULL; }
    // Length of the indexed text including separators
    uint64_t textSize() const { return (_h == NULL) ? 0 : _h->origLen; }
    uint64_t indexBytes() const { return (_h == NULL) ? 0 : _h->fileSize; }
    uint64_t tag() const { return (_h == NULL) ? 0 : _h->tag; }

    // Checksum of the entire index image, reads every page of a mapped index
    bool verify() const {
      if (_h == NULL) return false;
      return (_checksum((const uint8_t*) _h, _h->fileSize) == _h->checksum);
    }

    // Number of occurrences of [b, e) in the text
    template<typename TIter>
    uint64_t count(TIter b, TIter e) const {
      uint64_t lo, hi;
      return _range(b, e, lo, hi) ? (hi - lo) : 0;
    }

    // Start offsets (in the original text) of all occurrences of [b, e), unsorted
    template<typename TIter>
    uint64_t locate(TIter b, TIter e, THits& hits) const {
      hits.clear();
      uint64_t lo, hi;
      if (!_range(b, e, lo, hi)) return 0;
      hits.reserve((std::size_t) std::min(hi - lo, (uint64_t) 1 << 16));
      for(uint64_t row = lo; row < hi; ++row) {
	uint64_t pos = 0;
	if (!_sa(row, pos)) {
	  // Damaged index
	  hits.clear();
	  return 0;
	}
	hits.push_back(_toOriginal(pos));
      }
      return hits.size();
    }

  private:
    struct Header {
      char magic[8];        // "TRACYFM" + 0
      uint64_t version;     // Format version
      uint64_t endian;      // 0x0102030405060708 as written by the builder
      uint64_t fileSize;    // Total image size in bytes
      uint64_t origLen;     // Length of the original text
      uint64_t rows;        // Collapsed text length + 1 (sentinel)
      uint64_t C[4];        // First row of suffixes starting with A, C, G, T
      uint64_t saRate;      // Every saRate-th row has a suffix array sample
      uint64_t saWidth;     // 4 or 8 bytes per sample
      uint64_t nBlocks;
      uint64_t nSamples;
      uint64_t nExc;        // Rows whose BWT symbol is a separator or the sentinel
      uint64_t nRuns;       // Collapsed non-ACGT runs
      uint64_t checksum;    // Checksum of the image, computed with this field set to zero
      uint64_t tag;         // Caller-defined identifier of the indexed text, e.g., a hash of the chromosome lengths
      uint64_t reserved[14];
    };

    struct Block {
      uint64_t cnt[4];      // Occurrences of each 2-bit code before this block
      uint64_t w[12];       // 384 BWT symbols, 2 bits each
    };
    static_assert(sizeof(Header) == 256, "DnaFM::Header layout");
    static_assert(sizeof(Block) == 128, "DnaFM::Block layout");

    static const uint64_t BLOCKBASES = 384;
    static const uint64_t VERSION = 1;

    void* _map;
    uint64_t _mapSize;
    uint64_t _tag;
    std::vector<uint64_t> _own;    // Owned image (in-memory build, or non-mmap platforms)
    const Header* _h;
    const Block* _blocks;
    const uint8_t* _samples;
    const uint64_t* _excRow;
    const uint64_t* _excSa;
    const uint64_t* _runPos;
    const uint64_t* _runDelta;

    static inline uint8_t _code(char const c) {
      switch (c) {
      case 'A': return 0;
      case 'C': return 1;
      case 'G': return 2;
      case 'T': return 3;
      default: return 4;
      }
    }

    // Word-wise multiplicative hash of the image, the checksum field itself is skipped
    static inline uint64_t _checksum(const uint8_t* base, uint64_t const size) {
      uint64_t const skip = offsetof(Header, checksum) / 8;
      uint64_t const words = size / 8;
      uint64_t hsh = 0x9E3779B97F4A7C15ULL ^ size;
      for(uint64_t i = 0; i < words; ++i) {
	if (i == skip) continue;
	uint64_t w;
	std::memcpy(&w, base + 8 * i, 8);
	hsh = (hsh ^ w) * 0x9E3779B97F4A7C15ULL;
	hsh ^= (hsh >> 29);
      }
      return hsh;
    }

    static inline uint64_t _pad8(uint64_t const x) { return (x + 7) & ~((uint64_t) 7); }

    static inline uint64_t _imageSize(Header const& h) {
      return sizeof(Header) + h.nBlocks * sizeof(Block) + _pad8(h.nSamples * h.saWidth) + 2 * h.nExc * sizeof(uint64_t) + 2 * h.nRuns * sizeof(uint64_t);
    }

    bool _attach(const uint8_t* base, uint64_t const size) {
      if (size < sizeof(Header)) return false;
      const Header* h = (const Header*) base;
      if (std::memcmp(h->magic, "TRACYFM", 8) != 0) return false;
      if ((h->version != VERSION) || (h->endian != 0x0102030405060708ULL)) return false;
      if ((h->saRate == 0) || ((h->saWidth != 4) && (h->saWidth != 8))) return false;
      if ((size % 8) || (h->fileSize != size) || (h->rows == 0)) return false;
      // Guard the size arithmetic against corrupt headers before trusting any offset
      if ((h->rows > 8 * size) || (h->nBlocks > size) || (h->nSamples > size) || (h->nExc > size) || (h->nRuns > size)) return false;
      if (_imageSize(*h) != size) return false;
      if ((h->nBlocks != h->rows / BLOCKBASES + 1) || (h->nSamples != (h->rows - 1) / h->saRate + 1)) return false;
      if ((h->saWidth == 4) && (h->rows > (uint64_t) std::numeric_limits<uint32_t>::max())) return false;
      if ((h->nExc == 0) || (h->nExc != h->nRuns + 1) || (h->origLen < h->rows - 1)) return false;
      if ((h->C[0] == 0) || (h->C[0] > h->C[1]) || (h->C[1] > h->C[2]) || (h->C[2] > h->C[3]) || (h->C[3] > h->rows)) return false;
      const uint8_t* p = base + sizeof(Header);
      _blocks = (const Block*) p;
      p += h->nBlocks * sizeof(Block);
      _samples = p;
      p += _pad8(h->nSamples * h->saWidth);
      _excRow = (const uint64_t*) p;
      p += h->nExc * sizeof(uint64_t);
      _excSa = (const uint64_t*) p;
      p += h->nExc * sizeof(uint64_t);
      _runPos = (const uint64_t*) p;
      p += h->nRuns * sizeof(uint64_t);
      _runDelta = (const uint64_t*) p;
      // The small tables are validated entirely
      for(uint64_t i = 0; i < h->nExc; ++i) {
	if ((_excRow[i] >= h->rows) || (_excSa[i] >= h->rows) || ((i) && (_excRow[i - 1] >= _excRow[i]))) return false;
      }
      for(uint64_t i = 0; i < h->nRuns; ++i) {
	if ((_runPos[i] >= h->rows) || (_runDelta[i] > h->origLen) || ((i) && ((_runPos[i - 1] >= _runPos[i]) || (_runDelta[i - 1] > _runDelta[i])))) return false;
      }
      _h = h;
      return true;
    }

    // Bit 2k is set iff symbol k of the packed word equals code c
    static inline uint64_t _match(uint64_t const w, uint8_t const c) {
      uint64_t const x = w ^ (c * 0x5555555555555555ULL);
      return ~(x | (x >> 1)) & 0x5555555555555555ULL;
    }

    // Occurrences of 2-bit code c in BWT[0, i), exceptions counted as code 0
    inline uint64_t _rankRaw(uint8_t const c, uint64_t const i) const {
      Block const& b = _blocks[i / BLOCKBASES];
      uint32_t const r = i % BLOCKBASES;
      uint32_t const full = r >> 5;
      uint64_t cnt = b.cnt[c];
      for(uint32_t j = 0; j < full; ++j) cnt += __builtin_popcountll(_match(b.w[j], c));
      uint32_t const rem = r & 31;
      if (rem) cnt += __builtin_popcountll(_match(b.w[full], c) & ((1ULL << (2 * rem)) - 1));
      return cnt;
    }

    inline uint64_t _excBefore(uint64_t const i) const {
      return std::lower_bound(_excRow, _excRow + _h->nExc, i) - _excRow;
    }

    inline uint64_t _rank(uint8_t const c, uint64_t const i) const {
      return (c == 0) ? (_rankRaw(c, i) - _excBefore(i)) : _rankRaw(c, i);
    }

    template<typename TIter>
    bool _range(TIter b, TIter e, uint64_t& lo, uint64_t& hi) const {
      if ((_h == NULL) || (b == e)) return false;
      lo = 0;
      hi = _h->rows;
      while (e != b) {
	--e;
	uint8_t const c = _code(*e);
	if (c > 3) return false;
	lo = _h->C[c] + _rank(c, lo);
	hi = _h->C[c] + _rank(c, hi);
	if ((lo >= hi) || (hi > _h->rows)) return false;
      }
      return true;
    }

    // Suffix array value (collapsed coordinates) of a row, false for a damaged index
    inline bool _sa(uint64_t row, uint64_t& pos) const {
      uint64_t steps = 0;
      while (row % _h->saRate) {
	uint8_t const c = (_blocks[row / BLOCKBASES].w[(row % BLOCKBASES) >> 5] >> (2 * (row & 31))) & 3;   // BLOCKBASES is a multiple of 32
	if (c == 0) {
	  uint64_t const idx = _excBefore(row);
	  if ((idx < _h->nExc) && (_excRow[idx] == row)) {
	    pos = _excSa[idx] + steps;
	    return (pos < _h->rows);
	  }
	  row = _h->C[0] + _rankRaw(0, row) - idx;
	} else row = _h->C[c] + _rankRaw(c, row);
	++steps;
	if ((row >= _h->rows) || (steps >= _h->rows)) return false;
      }
      uint64_t const k = row / _h->saRate;
      uint64_t v = 0;
      if (_h->saWidth == 4) { uint32_t v32; std::memcpy(&v32, _samples + 4 * k, 4); v = v32; }
      else std::memcpy(&v, _samples + 8 * k, 8);
      pos = v + steps;
      return (pos < _h->rows);
    }

    inline uint64_t _toOriginal(uint64_t const p) const {
      uint64_t const idx = std::upper_bound(_runPos, _runPos + _h->nRuns, p) - _runPos;
      return idx ? (p + _runDelta[idx - 1]) : p;
    }

    template<typename TInt>
    bool _build(std::string& text, uint64_t const origLen, std::vector<uint64_t> const& runPos, std::vector<uint64_t> const& runDelta, uint32_t const saRate) {
      uint64_t const n = text.size();
      std::vector<TInt> sa;
      fmdetail::saIs((const uint8_t*) text.data(), n, 4, sa);

      Header h;
      std::memset(&h, 0, sizeof(Header));
      std::memcpy(h.magic, "TRACYFM", 8);
      h.version = VERSION;
      h.endian = 0x0102030405060708ULL;
      h.origLen = origLen;
      h.rows = n + 1;
      h.saRate = saRate;
      h.saWidth = sizeof(TInt);
      h.tag = _tag;
      h.nBlocks = h.rows / BLOCKBASES + 1;
      h.nSamples = (h.rows - 1) / saRate + 1;
      h.nExc = runPos.size() + 1;
      h.nRuns = runPos.size();
      h.fileSize = _imageSize(h);
      uint64_t symCount[5] = {0, 0, 0, 0, 0};
      for(uint64_t i = 0; i < n; ++i) ++symCount[(uint8_t) text[i]];
      h.C[0] = 1 + symCount[0];
      for(uint32_t c = 1; c < 4; ++c) h.C[c] = h.C[c - 1] + symCount[c];

      _own.assign(h.fileSize / 8, 0);
      uint8_t* base = (uint8_t*) _own.data();
      std::memcpy(base, &h, sizeof(Header));
      Block* blocks = (Block*) (base + sizeof(Header));
      uint8_t* samples = (uint8_t*) (blocks + h.nBlocks);
      uint64_t* excRow = (uint64_t*) (samples + _pad8(h.nSamples * h.saWidth));
      uint64_t* excSa = excRow + h.nExc;
      uint64_t* rPos = excSa + h.nExc;
      uint64_t* rDelta = rPos + h.nRuns;
      if (h.nRuns) {
	std::memcpy(rPos, runPos.data(), h.nRuns * sizeof(uint64_t));
	std::memcpy(rDelta, runDelta.data(), h.nRuns * sizeof(uint64_t));
      }

      uint64_t running[4] = {0, 0, 0, 0};
      uint64_t nexc = 0;
      for(uint64_t row = 0; row < h.rows; ++row) {
	uint64_t const pos = (row == 0) ? n : (uint64_t) sa[row - 1];
	if ((row + 32 < h.rows) && (sa[row + 31] > 0)) __builtin_prefetch(text.data() + sa[row + 31] - 1);
	if (row % BLOCKBASES == 0) {
	  Block& b = blocks[row / BLOCKBASES];
	  for(uint32_t c = 0; c < 4; ++c) b.cnt[c] = running[c];
	}
	if (row % saRate == 0) {
	  TInt const v = (TInt) pos;
	  std::memcpy(samples + sizeof(TInt) * (row / saRate), &v, sizeof(TInt));
	}
	uint8_t const sym = (pos == 0) ? 0 : (uint8_t) text[pos - 1];   // 0: sentinel or separator
	uint8_t c = 0;
	if (sym == 0) {
	  excRow[nexc] = row;
	  excSa[nexc] = pos;
	  ++nexc;
	} else c = sym - 1;
	blocks[row / BLOCKBASES].w[(row % BLOCKBASES) >> 5] |= ((uint64_t) c) << (2 * (row & 31));
	++running[c];
      }
      // Trailing block needs its checkpoint if rows is a multiple of BLOCKBASES
      if (h.rows % BLOCKBASES == 0) {
	Block& b = blocks[h.rows / BLOCKBASES];
	for(uint32_t c = 0; c < 4; ++c) b.cnt[c] = running[c];
      }
      std::string().swap(text);
      std::vector<TInt>().swap(sa);
      if (nexc != h.nExc) { close(); return false; }
      uint64_t const cs = _checksum(base, h.fileSize);
      std::memcpy(base + offsetof(Header, checksum), &cs, 8);
      if (!_attach(base, h.fileSize)) { close(); return false; }
      return true;
    }
  };

}

#endif
