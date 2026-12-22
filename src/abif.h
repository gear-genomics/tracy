#ifndef ABIF_H
#define ABIF_H

#include <vector>
#include <iostream>
#include <sstream>
#include <cmath>
#include <fstream>
#include <string>
#include <iterator>
#include <algorithm>
#include <stdint.h>

#include <boost/filesystem.hpp>

namespace tracy
{

struct Abif {
  std::string key;
  std::string name;
  int32_t number;
  int16_t etype;
  int16_t esize;
  int32_t nelements;
  int32_t dsize;
  int32_t doffset;
};

struct Trace {
  typedef int32_t TValue;
  typedef std::vector<TValue> TMountains;
  typedef std::vector<TMountains> TACGTMountains;
  typedef std::vector<uint8_t> TQual;

  uint32_t leadingGaps;
  uint32_t trailingGaps;
  std::string basecalls1;
  std::string basecalls2;
  TQual qual;
  TMountains basecallpos;
  TACGTMountains traceACGT;

  Trace() : leadingGaps(0), trailingGaps(0) {}
};


struct BaseCalls {
  typedef Trace::TValue TValue;
  typedef std::vector<TValue> TPosition;
  typedef std::vector<uint8_t> TEstQual;
  
  std::string consensus;
  std::string primary;
  std::string secondary;
  std::string secDecompose;
  TPosition bcPos;
  TEstQual estQual;
};


template<typename TValue>
inline std::string
_toString(TValue const a) {
  std::stringstream ss;
  ss << a;
  return ss.str();
}

// Escape a string for JSON output
inline std::string
_jsonEscape(std::string const& str) {
  std::string out;
  for(uint32_t i = 0; i < str.size(); ++i) {
    unsigned char ch = (unsigned char) str[i];
    if (ch == '"') out += "\\\"";
    else if (ch == '\\') out += "\\\\";
    else if ((ch < 32) || (ch > 126)) out += "_";
    else out.push_back(str[i]);
  }
  return out;
}

// Check that an output file can be created
inline bool
_outputWritable(std::string const& path) {
  bool existed = boost::filesystem::exists(path);
  std::ofstream probe(path.c_str(), std::ios::app);
  bool ok = probe.good();
  probe.close();
  if ((ok) && (!existed)) boost::filesystem::remove(path);
  if (!ok) std::cerr << "Output file cannot be created: " << path << std::endl;
  return ok;
}

inline std::string
trimmedSeq(std::string const& str, uint32_t const ltrim, uint32_t const rtrim) {
  if (ltrim + rtrim + 1 >= str.size()) return str;
  else {
    uint32_t len = str.size() - ltrim - rtrim;
    return str.substr(ltrim, len);
  }
}
 
template<typename TACGTMountains, typename TMountains>
inline bool
peak(TACGTMountains const& trace, float const s, float const e, TMountains& pVal, TMountains& pIdx) {
  typedef typename TMountains::value_type TValue;
  if ((int32_t) (std::floor(s)) == (int32_t) (std::floor(e))) return false; // too small
  for(uint32_t k = 0; k<4; ++k) {
    TValue bestIdx = (int32_t) (std::floor(s));
    TValue bestVal = (TValue) 0;
    for(int32_t i = std::max(1, (int32_t) std::floor(s)); i < std::min((int32_t) (trace[k].size() - 1), (int32_t) std::floor(e)); ++i) {
      if (((trace[k][i-1] <= trace[k][i]) && (trace[k][i] > trace[k][i+1])) || ((trace[k][i-1] < trace[k][i]) && (trace[k][i] >= trace[k][i+1]))) {
	if (trace[k][i] > bestVal) {
	  bestIdx = (TValue) i;
	  bestVal = (TValue) trace[k][i];
	}
      }
    }
    pVal.push_back(bestVal);
    pIdx.push_back(bestIdx);
  }
  return true;
}

inline std::string
expandIUPAC(char const c) {
  if (c == 'A') return "A";
  else if (c == 'C') return "C";
  else if (c == 'G') return "G";
  else if (c == 'T') return "T";
  else if (c == 'N') return "N";
  else if (c == 'R') return "A|G";
  else if (c == 'Y') return "C|T";
  else if (c == 'S') return "C|G";
  else if (c == 'W') return "A|T";
  else if (c == 'K') return "G|T";
  else if (c == 'M') return "A|C";
  else return "N";
}
		  
   
template<typename TMountains>
inline char
iupac(TMountains const& p) {
  if (p.size() == 1) {
    if (p[0] == 0) return 'A';
    else if (p[0] == 1) return 'C';
    else if (p[0] == 2) return 'G';
    else if (p[0] == 3) return 'T';
  } else if (p.size() == 2) {
    if ((p[0] == 0) && (p[1] == 2)) return 'R';
    else if ((p[0] == 1) && (p[1] == 3)) return 'Y';
    else if ((p[0] == 1) && (p[1] == 2)) return 'S';
    else if ((p[0] == 0) && (p[1] == 3)) return 'W';
    else if ((p[0] == 2) && (p[1] == 3)) return 'K';
    else if ((p[0] == 0) && (p[1] == 1)) return 'M';
  }
  return 'N';
}

inline bool
isAmbiguous(char const n) {
  if ((n == 'A') || (n == 'C') || (n == 'G') || (n == 'T')) return false;
  else return true;
}
  

inline char
iupac(char const one, char const two) {
  typedef Trace::TMountains TMountains;
  typedef TMountains::value_type TValue;
  TMountains p(2, 0);
  if (one == 'A') p[0] = 0;
  else if (one == 'C') p[0] = 1;
  else if (one == 'G') p[0] = 2;
  else if (one == 'T') p[0] = 3;
  if (two == 'A') p[1] = 0;
  else if (two == 'C') p[1] = 1;
  else if (two == 'G') p[1] = 2;
  else if (two == 'T') p[1] = 3;
  if (p[1] < p[0]) {
    TValue tmp = p[0];
    p[0] = p[1];
    p[1] = tmp;
  }
  return iupac(p);
}


  inline std::pair<uint32_t, double>
  findBestTraceSection(BaseCalls const& bc, std::vector<int32_t>& penalty, uint32_t const win) {
    // Secondary basecalls != [ACGT]
    uint32_t halfwin = (uint32_t) (win / 2);
    int32_t ambiguous = 0;
    for (uint32_t i = 0; ((i < win) && (i < bc.secondary.size())); ++i) {
      if (isAmbiguous(bc.secondary[i])) ++ambiguous;
    }
    for(uint32_t i = 0; ((i < halfwin) && (i < bc.secondary.size())); ++i) penalty[i] = ambiguous;
    for(uint32_t i = win; i < bc.secondary.size(); ++i) {
      if (isAmbiguous(bc.secondary[i-win])) --ambiguous;
      if (isAmbiguous(bc.secondary[i])) ++ambiguous;
      penalty[i - halfwin] = ambiguous;
    }
    for(uint32_t i = bc.secondary.size() - halfwin; i < bc.secondary.size(); ++i) penalty[i] = ambiguous;

    // Mean basecall distance
    double meanDist = 0;
    for(uint32_t i = 1; i < bc.secondary.size(); ++i) meanDist += (bc.bcPos[i] - bc.bcPos[i-1]);
    if (bc.secondary.size() > 1) meanDist /= (bc.secondary.size() - 1);
    
    // Peak distance
    uint32_t peakVar = 0;
    for(uint32_t i = 0; (i + win < bc.secondary.size()); ++i) {
      uint32_t oldPos = 0;
      if (i>0) oldPos = bc.bcPos[i-1];
      uint32_t minDist = bc.bcPos[bc.secondary.size() - 1];
      uint32_t maxDist = 0;
      for(uint32_t k = 0; k < win; ++k) {
	uint32_t dist = bc.bcPos[i+k] - oldPos;
	oldPos = bc.bcPos[i+k];
	if (dist < minDist) minDist = dist;
	if (dist > maxDist) maxDist = dist;
      }
      peakVar = (int32_t) ( (std::abs((double) maxDist - meanDist) + std::abs((double) minDist - meanDist)) / 2);
      penalty[i + halfwin] += peakVar;
      if (i == 0) {
	for(uint32_t k = 0; k < halfwin; ++k) penalty[k] += peakVar;
      }
    }
    for(uint32_t i = bc.secondary.size() - halfwin; i < bc.secondary.size(); ++i) penalty[i] += peakVar;

    // Try to identify best 10% window
    uint32_t sourcewin = (int32_t) (0.1 * bc.secondary.size());
    if (sourcewin < 1) sourcewin = 1;
    uint32_t bestIdx = 0;
    int32_t bestVal = 99999999;
    for(uint32_t i = 0; ((i + sourcewin) < bc.secondary.size()); ++i) {
      int32_t penval = 0;
      for(uint32_t k = 0; k < sourcewin; ++k) penval += penalty[i+k];
      if (penval < bestVal) {
	bestVal = penval;
	bestIdx = i + (int32_t) (sourcewin / 2);
      }
    }
    double perBasePenalty = ((double) bestVal / (double) sourcewin);
    return std::make_pair(bestIdx, perBasePenalty);
  }

  inline uint32_t
  findBestTraceSection(BaseCalls const& bc) {
    uint32_t win = 10;
    std::vector<int32_t> penalty(bc.secondary.size(), 0);
    typedef std::pair<uint32_t, double> TIdxVal;
    TIdxVal idxval = findBestTraceSection(bc, penalty, win);
    return idxval.first;
  }


  inline void
  estimateQualities(BaseCalls& bc) {
    bc.estQual.resize(bc.primary.size(), 0);
    
    // Screening window
    uint32_t win = 10;
    std::vector<int32_t> penalty(bc.secondary.size(), 0);
    findBestTraceSection(bc, penalty, win);

    // Fixed penalty scale so that qualities are comparable across traces
    double scaling = 5.0;
    for(uint32_t i = 0; i < penalty.size(); ++i) {
      int32_t newVal = int(60.0 - scaling * (double) penalty[i]);
      if (newVal < 0) newVal = 0;
      if (newVal > 60) newVal = 60;
      bc.estQual[i] = (uint8_t) newVal;
    }
  }
 

inline std::string
readBinStr(std::vector<char> const& buffer, int32_t pos, int32_t len) {
  return std::string(buffer.begin() + pos, buffer.begin() + pos + len);
}

inline uint8_t
readBinUI8(std::vector<char> const& buffer, int32_t pos) {
  return (uint8_t)(buffer[pos]);
}

inline int32_t
readBinI32(std::vector<char> const& buffer, int32_t pos) {
  return (int32_t) (((uint32_t)(uint8_t)(buffer[pos])<<24) | ((uint32_t)(uint8_t)(buffer[pos+1])<<16) | ((uint32_t)(uint8_t)(buffer[pos+2])<<8) | ((uint32_t)(uint8_t)(buffer[pos+3])));
}

inline int16_t
readBinI16(std::vector<char> const& buffer, int32_t pos) {
  return (((uint16_t) 0) | ((uint8_t)(buffer[pos])<<8) | ((uint8_t)(buffer[pos+1])));
}

inline std::string
replaceNonDna(std::string const& str) {
  std::string out;
  for(uint32_t i = 0; i<str.size();++i) {
    if ((str[i] == 'A') || (str[i] == 'C') || (str[i] == 'G') || (str[i] == 'T')) out = out.append(str, i, 1);
    else out = out.append("N");
  }
  return out;
}

// Check valid range
inline bool
_validRange(std::size_t const bufsize, int64_t const pos, int64_t const len) {
  return ((pos >= 0) && (len >= 0) && (pos <= (int64_t) bufsize) && (len <= (int64_t) bufsize - pos));
}

// Valid trace?
inline bool
_getTextLine(std::istream& in, std::string& line) {
  line.clear();
  std::streambuf* sb = in.rdbuf();
  bool any = false;
  for(;;) {
    int ch = sb->sbumpc();
    if (ch == std::char_traits<char>::eof()) {
      if (!any) in.setstate(std::ios::eofbit | std::ios::failbit);
      break;
    }
    any = true;
    if (ch == '\n') break;
    if (ch == '\r') {
      if (sb->sgetc() == '\n') sb->sbumpc();
      break;
    }
    line.push_back((char) ch);
  }
  if ((line.size() >= 3) && ((uint8_t) line[0] == 0xEF) && ((uint8_t) line[1] == 0xBB) && ((uint8_t) line[2] == 0xBF)) line.erase(0, 3);
  return any;
}

inline bool
_isFastaFile(std::string const& path) {
  std::ifstream f(path.c_str(), std::ios::binary | std::ios::in);
  if (!f.is_open()) return false;
  char buf[4096];
  f.read(buf, 4096);
  std::streamsize n = f.gcount();
  std::streamsize i = 0;
  if ((n >= 3) && ((uint8_t) buf[0] == 0xEF) && ((uint8_t) buf[1] == 0xBB) && ((uint8_t) buf[2] == 0xBF)) i = 3;
  for(; i < n; ++i) {
    if ((buf[i] == '\n') || (buf[i] == '\r') || (buf[i] == ' ') || (buf[i] == '\t')) continue;
    return (buf[i] == '>');
  }
  return false;
}

inline bool
_validateTrace(Trace& tr) {
  if (tr.traceACGT.size() != 4) {
    std::cerr << "Trace file lacks signal channels!" << std::endl;
    return false;
  }
  for(uint32_t k = 0; k < 4; ++k) {
    if ((tr.traceACGT[k].empty()) || (tr.traceACGT[k].size() != tr.traceACGT[0].size())) {
      std::cerr << "Trace file has missing or inconsistent signal channels!" << std::endl;
      return false;
    }
  }
  if (tr.basecallpos.size() > 30000) {
    std::cerr << "Trace file has more than 30,000 basecalls, this is not a Sanger chromatogram!" << std::endl;
    return false;
  }
  if (tr.basecallpos.empty()) {
    std::cerr << "File lacks basecalls!" << std::endl;
    return false;
  }
  for(uint32_t i = 0; i < tr.basecallpos.size(); ++i) {
    if ((tr.basecallpos[i] < 0) || (tr.basecallpos[i] >= (int32_t) tr.traceACGT[0].size()) || ((i > 0) && (tr.basecallpos[i] < tr.basecallpos[i-1]))) {
      std::cerr << "Trace file has invalid basecall positions!" << std::endl;
      return false;
    }
  }
  for(uint32_t k = 0; k < 4; ++k) {
    for(uint32_t i = 0; i < tr.traceACGT[k].size(); ++i) {
      if (tr.traceACGT[k][i] < 0) tr.traceACGT[k][i] = 0;
    }
  }
  return true;
}

inline bool
readab(std::string const& filename, Trace& tr) {
  typedef Trace::TACGTMountains TACGTMountains;
  typedef TACGTMountains::value_type TMountains;
  TACGTMountains trace(4, TMountains());
  std::string acgtOrder;
  std::string pbas[2];
  TMountains ploc[2];
  Trace::TQual pcon[2];

  // Read the mountains
  std::ifstream bfile(filename.c_str(), std::ios_base::binary | std::ios::ate);
  if (!bfile.good()) {
    std::cerr << "Trace file cannot be opened!" << std::endl;
    return false;
  }
  std::streamsize bsize = bfile.tellg();
  if (bsize < 34) {
    std::cerr << "File is not in ABIF format!" << std::endl;
    return false;
  }
  bfile.seekg(0, std::ios::beg);
  std::vector<char> buffer(bsize);
  if (!bfile.read(buffer.data(), bsize)) {
    std::cerr << "Trace file cannot be read!" << std::endl;
    return false;
  }
  bfile.close();
  std::string filetype = readBinStr(buffer, 0, 4);
  if (filetype != "ABIF") {
    std::cerr << "File is not in ABIF format!" << std::endl;
    return false;
  }
  int16_t esize = readBinI16(buffer, 16);
  int32_t nelements = readBinI32(buffer, 18);
  int32_t offset = readBinI32(buffer, 26);
  if ((esize < 28) || (nelements < 0) || (!_validRange(buffer.size(), offset, (int64_t) nelements * (int64_t) esize))) {
    std::cerr << "ABIF directory is corrupt or truncated!" << std::endl;
    return false;
  }

  // Get all ABIF records
  std::vector<Abif> abi;
  for (int32_t i = 0; i < nelements; ++i) {
    int32_t ofs = i * esize + offset;
    Abif ab;
    ab.name = readBinStr(buffer, ofs, 4);
    ab.number = readBinI32(buffer, ofs + 4);
    ab.etype = readBinI16(buffer, ofs + 8);
    ab.esize = readBinI16(buffer, ofs + 10);
    ab.nelements = readBinI32(buffer, ofs + 12);
    ab.dsize = readBinI32(buffer, ofs + 16);
    ab.doffset = readBinI32(buffer, ofs + 20);
    ab.key = ab.name + "." + _toString(ab.number);
    if (ab.name == "PCON") ab.etype = 1;
    abi.push_back(ab);
  }
    
  // Get required fields
  for(uint32_t i = 0; i < abi.size(); ++i) {
    std::string const& key = abi[i].key;
    bool isStr = ((key == "PBAS.1") || (key == "PBAS.2") || (key == "P2BA.1") || (key == "FWO_.1"));
    bool isShort = ((key == "PLOC.1") || (key == "PLOC.2") || (key == "DATA.9") || (key == "DATA.10") || (key == "DATA.11") || (key == "DATA.12"));
    bool isByte = ((key == "PCON.1") || (key == "PCON.2"));
    if ((!isStr) && (!isShort) && (!isByte)) continue;
    if ((isStr) && (abi[i].etype != 2)) continue;
    if ((isShort) && (abi[i].etype != 4)) continue;
    int32_t ofsraw = i * esize + offset + 20;
    if (abi[i].dsize > 4) ofsraw = abi[i].doffset;
    int64_t elemsize = (isShort) ? 2 : 1;
    int32_t nel = abi[i].nelements;
    if ((nel < 0) || (!_validRange(buffer.size(), ofsraw, (int64_t) nel * elemsize))) {
      std::cerr << "ABIF record " << key << " is corrupt or truncated!" << std::endl;
      return false;
    }
    if (isStr) {
      std::string val = readBinStr(buffer, ofsraw, nel);
      if (key == "PBAS.2") pbas[1] = replaceNonDna(val);
      else if (key == "PBAS.1") pbas[0] = replaceNonDna(val);
      else if (key == "P2BA.1") tr.basecalls2 = replaceNonDna(val);
      else if (key == "FWO_.1") acgtOrder = val;
    } else if (isShort) {
      TMountains* target = NULL;
      if (key == "PLOC.2") target = &ploc[1];
      else if (key == "PLOC.1") target = &ploc[0];
      else if (key == "DATA.9") target = &trace[0];
      else if (key == "DATA.10") target = &trace[1];
      else if (key == "DATA.11") target = &trace[2];
      else if (key == "DATA.12") target = &trace[3];
      target->clear();
      target->reserve(nel);
      for(int32_t k = 0; k < nel; ++k) target->push_back(readBinI16(buffer, ofsraw + k*2));
    } else {
      Trace::TQual& target = (key == "PCON.2") ? pcon[1] : pcon[0];
      target.clear();
      for(int32_t k = 0; k < nel; ++k) target.push_back(readBinUI8(buffer, ofsraw + k));
    }
  }
  tr.basecallpos = (ploc[1].empty()) ? ploc[0] : ploc[1];
  tr.basecalls1 = (pbas[1].empty()) ? pbas[0] : pbas[1];
  tr.qual = (pcon[1].empty()) ? pcon[0] : pcon[1];

  // Fix size of basecall vectors, only the basecall positions are mandatory
  // The secondary basecalls (P2BA.1) are often shorter than the basecall positions,
  // the trace is clipped at the length of the shortest basecall record
  uint32_t minsize = tr.basecallpos.size();
  if (tr.basecalls1.size()) minsize = std::min(minsize, (uint32_t) tr.basecalls1.size());
  if (tr.basecalls2.size()) minsize = std::min(minsize, (uint32_t) tr.basecalls2.size());
  if (tr.qual.size()) minsize = std::min(minsize, (uint32_t) tr.qual.size());
  tr.basecallpos.resize(minsize);
  tr.basecalls1.resize(minsize, 'N');
  tr.basecalls2.resize(minsize, 'N');
  tr.qual.resize(minsize, 0);

  // Assign trace
  tr.traceACGT.clear();
  tr.traceACGT.resize(4, TMountains());
  for(uint32_t i = 0; ((i < acgtOrder.size()) && (i < 4)); ++i) {
    if (acgtOrder[i] == 'A') tr.traceACGT[0] = trace[i];
    else if (acgtOrder[i] == 'C') tr.traceACGT[1] = trace[i];
    else if (acgtOrder[i] == 'G') tr.traceACGT[2] = trace[i];
    else if (acgtOrder[i] == 'T') tr.traceACGT[3] = trace[i];
  }
  return _validateTrace(tr);
}


inline void
basecall(Trace const& tr, BaseCalls& bc, float sigratio) {
  typedef Trace::TMountains TMountains;
  typedef Trace::TValue TValue;
  
  // Get peak regions
  std::vector<float> st;
  std::vector<float> ed;
  TValue oldVal = 0;
  TValue lastDiff = 0;
  if (tr.basecallpos.empty()) return;
  for(uint32_t i = 0; i<tr.basecallpos.size(); ++i) {
    lastDiff = tr.basecallpos[i] - oldVal;
    st.push_back((float) tr.basecallpos[i] - 0.5 * (float) lastDiff);
    if (i > 0) ed.push_back((float) tr.basecallpos[i-1] + 0.5 * (float) lastDiff);
    oldVal = tr.basecallpos[i];
  }
  ed.push_back(tr.basecallpos[tr.basecallpos.size()-1] + 0.5 * lastDiff);

  // Call peaks
  std::vector<char> primary;
  std::vector<char> secondary;
  std::vector<char> consensus;
  for(uint32_t i = 0; i<st.size(); ++i) {
    TMountains pVal;
    TMountains pIdx;
    if (!peak(tr.traceACGT, st[i], ed[i], pVal, pIdx)) continue;
    // Estimate min. peak height
    int32_t midpoint = (int32_t) ((st[i] + ed[i]) / 2.0);
    if (midpoint >= std::floor(ed[i])) midpoint = std::floor(st[i]);
    if (midpoint < 0) midpoint = 0;
    if (midpoint >= (int32_t) tr.traceACGT[0].size()) midpoint = tr.traceACGT[0].size() - 1;
    TValue estVal = 1;
    for(uint32_t k = 0; k<4; ++k) {
      if (tr.traceACGT[k][midpoint] > estVal) estVal = tr.traceACGT[k][midpoint];
    }
    int32_t threshold = (int32_t) (sigratio * estVal);
    if ((pVal[0] <= threshold) && (pVal[1] <= threshold) && (pVal[2] <= threshold) && (pVal[3] <= threshold)) {
      // No peaks found, replace by midpoint
      for(uint32_t k = 0; k<4; ++k) {
	pIdx[k] = midpoint;
	pVal[k] = tr.traceACGT[k][midpoint];
      }
    }
    TValue maxVal = 1;
    for(uint32_t k = 0; k<4; ++k)
      if (pVal[k] > maxVal) maxVal = pVal[k];
    std::vector<float> srat;
    for(uint32_t k = 0; k<4; ++k)
      srat.push_back((float) pVal[k] / (float) maxVal);
    float bestRat = sigratio;
    int32_t selACGT = -1;
    TValue selPos = pIdx[0];
    int32_t validBases = 0;
    for(uint32_t k = 0; k<4; ++k) {
      if (srat[k] >= sigratio) {
	++validBases;
	if (srat[k] >= bestRat) {
	  bestRat = srat[k];
	  selPos = pIdx[k];
	  selACGT = k;
	}
      }
    }
    //std::cout << bc.bcPos.size() << ',' << primary.size() << ',' << validBases << ',' << selPos << std::endl;
    bc.bcPos.push_back(selPos);
    if ((validBases == 4) || (selACGT == -1)) {
      primary.push_back('N');
      secondary.push_back('N');
      consensus.push_back('N');
    } else if (validBases > 1) {
      if (selACGT == 0) primary.push_back('A');
      else if (selACGT == 1) primary.push_back('C');
      else if (selACGT == 2) primary.push_back('G');
      else if (selACGT == 3) primary.push_back('T');
      TMountains leftover;
      for(int32_t k = 0; k<4; ++k) 
	if ((k != selACGT) && (srat[k] >= sigratio)) leftover.push_back(k);
      secondary.push_back(iupac(leftover));
      consensus.push_back('N');
    } else {
      if (selACGT == 0) {
	primary.push_back('A');
	secondary.push_back('A');
	consensus.push_back('A');
      } else if (selACGT == 1) {
	primary.push_back('C');
	secondary.push_back('C');
	consensus.push_back('C');
      } else if (selACGT == 2) {
	primary.push_back('G');
	secondary.push_back('G');
	consensus.push_back('G');
      } else if (selACGT == 3) {
	primary.push_back('T');
	secondary.push_back('T');
	consensus.push_back('T');
      }
    }
  }
  bc.primary = std::string(primary.begin(), primary.end());
  bc.secondary = std::string(secondary.begin(), secondary.end());
  bc.consensus = std::string(consensus.begin(), consensus.end());

  // Estimate base qualities
  estimateQualities(bc);
}

inline void
traceTxtOut(std::string const& outfile, BaseCalls& bc, Trace const& tr, uint32_t const leftTrim, uint32_t const rightTrim) {
  typedef Trace::TValue TValue;
  uint32_t rtr = 0;
  if (rightTrim < bc.primary.size()) rtr = bc.primary.size() - rightTrim;
  uint32_t bcpos = 0;
  TValue idx = -1;
  if (!bc.bcPos.empty()) idx = bc.bcPos[bcpos];
  std::ofstream rfile(outfile.c_str());
  rfile << "pos\tpeakA\tpeakC\tpeakG\tpeakT\tbasenum\tprimary\tsecondary\tconsensus\tqual\ttrim" << std::endl;
  for(int32_t i = 0; i < (int32_t) tr.traceACGT[0].size(); ++i) {
    rfile << (i+1) << "\t";
    for(uint32_t k =0; k<4; ++k) rfile << tr.traceACGT[k][i] << "\t";
    if (idx == i) {
      rfile << (bcpos+1) << "\t";
      rfile << bc.primary[bcpos] << "\t" << bc.secondary[bcpos] << "\t" << bc.consensus[bcpos] << "\t" << (int32_t) bc.estQual[bcpos] << "\t";
      if ((bcpos < leftTrim) || (bcpos >= rtr)) rfile << "Y" << std::endl;
      else rfile << "N" << std::endl;
      if (bcpos < bc.bcPos.size() - 1) idx = bc.bcPos[++bcpos];
    } else rfile << "NA\tNA\tNA\tNA\tNA\tNA" << std::endl;
  }
}

}

#endif
