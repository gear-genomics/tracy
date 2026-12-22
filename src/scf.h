#ifndef SCF_H
#define SCF_H

#include <vector>
#include <iostream>
#include <sstream>
#include <cmath>
#include <fstream>
#include <string>
#include <iterator>
#include <algorithm>
#include <stdint.h>
#include <cctype>

#include "abif.h"

namespace tracy
{

inline int32_t
traceFormat(std::string const& filename) {
  std::ifstream bfile(filename.c_str(), std::ios_base::binary);
  char magic[4];
  int32_t ft = -1;
  if ((bfile.good()) && (bfile.read(magic, 4))) {
    std::string filetype(magic, magic + 4);
    if (filetype == "ABIF") ft = 0;
    else if (filetype == ".scf") ft = 1;
  }
  bfile.close();
  return ft;
}

  
  
inline bool
readscf(std::string const& filename, Trace& tr) {
  typedef Trace::TACGTMountains TACGTMountains;
  typedef TACGTMountains::value_type TMountains;
  tr.traceACGT.clear();
  tr.traceACGT.resize(4, TMountains());
    
  // Read the mountains
  std::ifstream bfile(filename.c_str(), std::ios_base::binary | std::ios::ate);
  if (!bfile.good()) {
    std::cerr << "Trace file cannot be opened!" << std::endl;
    return false;
  }
  std::streamsize bsize = bfile.tellg();
  if (bsize < 128) {
    std::cerr << "File is not in SCF format!" << std::endl;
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
  if (filetype != ".scf") {
    std::cerr << "File is not in SCF format!" << std::endl;
    return false;
  }

  // Header
  int32_t numSamplings = readBinI32(buffer, 4);
  int32_t offset = readBinI32(buffer, 8);
  int32_t numBases = readBinI32(buffer, 12);
  int32_t basesOffset = readBinI32(buffer, 24);
  std::string version = readBinStr(buffer, 36, 4);
  int32_t sampleSize = readBinI32(buffer, 40);
  if ((version.size() != 4) || (!std::isdigit((unsigned char) version[0])) || (version[1] != '.') || (!std::isdigit((unsigned char) version[2])) || (!std::isdigit((unsigned char) version[3]))) {
    std::cerr << "SCF file has an invalid version string!" << std::endl;
    return false;
  }
  float numericVersion = (float) (version[0] - '0') + 0.1 * (float) (version[2] - '0') + 0.01 * (float) (version[3] - '0');
  if (numericVersion <= 2.9) {
    std::cerr << "SCF version greater 2.9 required!" << std::endl;
    return false;
  }
  if (sampleSize == 1) {
    std::cerr << "SCF files with 8-bit samples are not supported!" << std::endl;
    return false;
  }
  if ((numSamplings < 0) || (!_validRange(buffer.size(), offset, (int64_t) numSamplings * 8))) {
    std::cerr << "SCF trace signal is corrupt or truncated!" << std::endl;
    return false;
  }
  if ((numBases < 0) || (!_validRange(buffer.size(), basesOffset, (int64_t) numBases * 4))) {
    std::cerr << "SCF basecalls are corrupt or truncated!" << std::endl;
    return false;
  }

  // Trace signal
  for(int32_t i = 0; i < 4; ++i) {
    tr.traceACGT[i].reserve(numSamplings);
    for(int64_t k = (int64_t) i * numSamplings; k < (int64_t) (i + 1) * numSamplings; ++k) {
      tr.traceACGT[i].push_back((uint16_t) readBinI16(buffer, offset + k * 2));
    }
    for(uint32_t k = 0; k < 2; ++k) {
      uint16_t prev = 0;
      for(uint32_t p = 0; p<tr.traceACGT[i].size(); ++p) {
	prev = (uint16_t) ((uint16_t) tr.traceACGT[i][p] + prev);
	tr.traceACGT[i][p] = prev;
      }
    }
  }

  // Basecall position
  for(int32_t k = 0; k < numBases; ++k) {
    tr.basecallpos.push_back(readBinI32(buffer, basesOffset + k * 4));
    tr.qual.push_back(0);
  }
  return _validateTrace(tr);
}


}

#endif
