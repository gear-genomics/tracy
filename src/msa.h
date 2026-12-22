#ifndef MSA_H
#define MSA_H

#include <boost/iostreams/filtering_streambuf.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/copy.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/device/file.hpp>
#include <boost/multi_array.hpp>
#include "gotoh.h"
#include "needle.h"

namespace tracy {

  
  template<typename TArray>
  inline void
  overwriteArray(TArray const& in, TArray& out) {
    typedef typename TArray::index TAIndex;
    out.resize(boost::extents[in.shape()[0]][in.shape()[1]]);
    //std::cerr << "Sequence alignment" << std::endl;
    for(TAIndex i = 0; i < (TAIndex) in.shape()[0]; ++i) {
      for(TAIndex j = 0; j < (TAIndex) in.shape()[1]; ++j) {
	out[i][j] = in[i][j];
	//std::cerr << out[i][j];
      }
      //std::cerr << std::endl;
    }
    //std::cerr << std::endl;
  }

  
  template<typename TConfig, typename TSeqProfiles, typename TDistArray>
  inline void
  distanceMatrix(TConfig const& c, TSeqProfiles const& sps, TDistArray& d) {
    for (uint32_t i = 0; i < sps.size(); ++i) {
      for (uint32_t j = i+1; j < sps.size(); ++j) {
	AlignConfig<true, true> alignconf;
	d[i][j] = gotohScore(sps[i], sps[j], alignconf, c.aliscore);
      }
    }
  }

  template<typename TDistArray, typename TDIndex>
  inline int
  closestPair(TDistArray const& d, TDIndex num, TDIndex& dI, TDIndex& dJ) {
    int dMax = -1;
    for (TDIndex i = 0; i<num; ++i) {
      for (TDIndex j = i+1; j<num; ++j) {
	if (d[i][j]>dMax) {
	  dMax = d[i][j];
	  dI = i;
	  dJ = j;
	}
      }
    }
    return dMax;
  }

  template<typename TDistArray, typename TPhylogeny, typename TDIndex>
  inline void
  updateDistanceMatrix(TDistArray& d, TPhylogeny const& p, TDIndex num, TDIndex& dI, TDIndex& dJ) {
    for (TDIndex i = 0; i < num; ++i) 
      if (p[i][0] == -1) 
	d[i][num] = std::max(((dI < i) ? d[dI][i] : d[i][dI]), ((dJ < i) ? d[dJ][i] : d[i][dJ]));
    for (TDIndex i = 0; i<dI; ++i) d[i][dI] = -1;
    for (TDIndex i = dI+1; i<num+1; ++i) d[dI][i] = -1;
    for (TDIndex i = 0; i<dJ; ++i) d[i][dJ] = -1;
    for (TDIndex i = dJ+1; i<num+1; ++i) d[dJ][i] = -1;
  }

  template<typename TDistArray, typename TPhylogeny, typename TDIndex>
  inline TDIndex
  upgma(TDistArray& d, TPhylogeny& p, TDIndex num) {
    TDIndex nn = num;
    for(;nn<2*num+1; ++nn) {
      TDIndex dI = 0;
      TDIndex dJ = 0;
      if (closestPair(d, nn, dI, dJ) == -1) break;
      p[dI][0] = nn;
      p[dJ][0] = nn;
      p[nn][1] = dI;
      p[nn][2] = dJ;
      updateDistanceMatrix(d, p, nn, dI, dJ);
    }
    return (nn > 0) ? (nn - 1) : 0;
  }

  template<typename TConfig, typename TSeqProfiles, typename TPhylogeny, typename TDIndex, typename TAlign, typename TProfile, typename TSeqIdx>
  inline void
  palign(TConfig const& c, TSeqProfiles const& sps, TPhylogeny const& p, TDIndex root, TAlign& align, TProfile& prof, TSeqIdx& sidx) {
    if ((p[root][1] == -1) && (p[root][2] == -1)) {
      align.resize(boost::extents[1][sps[root].shape()[1]]);
      for(uint32_t ind = 0; ind < sps[root].shape()[1]; ++ind) align[0][ind] = _profileConsChar(sps[root], ind);
      copyProfile(sps[root], prof);
      sidx.push_back(root);
    } else {
      TAlign align1;
      TProfile prof1;
      TSeqIdx sidx1;
      palign(c, sps, p, p[root][1], align1, prof1, sidx1);
      TAlign align2;
      TProfile prof2;
      TSeqIdx sidx2;
      palign(c, sps, p, p[root][2], align2, prof2, sidx2);
      AlignConfig<true, true> endFreeAlign;

      // Debug
      //std::cerr << prof1.shape()[0] << ',' << prof1.shape()[1] << std::endl;
      //std::cerr << align1.shape()[0] << ',' << align1.shape()[1] << std::endl;
      //std::cerr << prof2.shape()[0] << ',' << prof2.shape()[1] << std::endl;
      //std::cerr << align2.shape()[0] << ',' << align2.shape()[1] << std::endl;
      
      // Profile-to-profile alignment
      TAlign alignNew;
      gotoh(prof1, prof2, alignNew, endFreeAlign, c.aliscore);

      // The two groups need a true overlap, otherwise keep the larger group only
      int32_t numAligned = 0;
      int32_t numMatch = 0;
      for(uint32_t j = 0; j < alignNew.shape()[1]; ++j) {
	if ((alignNew[0][j] != '-') && (alignNew[1][j] != '-')) {
	  ++numAligned;
	  if (alignNew[0][j] == alignNew[1][j]) ++numMatch;
	}
      }
      if ((numAligned <= 25) || ((double) numMatch < c.matchFraction * (double) numAligned)) {
	if (align1.shape()[0] >= align2.shape()[0]) {
	  overwriteArray(align1, align);
	  copyProfile(prof1, prof);
	  sidx = sidx1;
	} else {
	  overwriteArray(align2, align);
	  copyProfile(prof2, prof);
	  sidx = sidx2;
	}
	return;
      }

      // Debug profile alignment
      //std::cerr << "Profile alignment" << std::endl;
      //for(uint32_t i = 0; i < alignNew.shape()[0]; ++i) {
      //for(uint32_t j = 0; j < alignNew.shape()[1]; ++j) std::cerr << alignNew[i][j];
	//std::cerr << std::endl;
      //}
      
      // Create new sequence alignment based on profile alignment
      TAlign alignCombined;
      uint32_t nSeq = align1.shape()[0] + align2.shape()[0];
      uint32_t nCol = alignNew.shape()[1];
      uint32_t a1p = 0;
      uint32_t a2p = 0;
      alignCombined.resize(boost::extents[nSeq][nCol]);
      for(uint32_t j = 0; j < nCol; ++j) {
	if (alignNew[0][j] != '-') {
	  for(uint32_t k = 0; k < align1.shape()[0]; ++k) alignCombined[k][j] = align1[k][a1p];
	  ++a1p;
	} else {
	  for(uint32_t k = 0; k < align1.shape()[0]; ++k) alignCombined[k][j] = '-';
	}
	if (alignNew[1][j] != '-') {
	  uint32_t ind = 0;
	  for(uint32_t k = align1.shape()[0]; k < nSeq; ++k) alignCombined[k][j] = align2[ind++][a2p];
	  ++a2p;
	} else {
	  for(uint32_t k = align1.shape()[0]; k < nSeq; ++k) alignCombined[k][j] = '-';
	}
      }

      // Overwrite old alignment                                                   
      overwriteArray(alignCombined, align);

      // Create alignment profile
      _createProfile(align, prof);

      // Create sequence index
      sidx.resize(nSeq);
      for(uint32_t k = 0; k < sidx1.size(); ++k) sidx[k] = sidx1[k];
      uint32_t ind = 0;
      for(uint32_t k = sidx1.size(); k < nSeq; ++k) sidx[k] = sidx2[ind++];
    }
  }

  template<typename TConfig, typename TAlign>
  inline void
  consensus(TConfig const& c, TAlign const& align, std::string& gapped, std::string& cs, std::string& qstr, bool ignoreLast) {
    typedef typename TAlign::index TAIndex;

    // Ignore last sequence?
    uint32_t getRidOffRef = 0;
    if (ignoreLast) getRidOffRef = 1;
    
    // Calculate coverage
    typedef boost::multi_array<bool, 2> TFlag;
    TFlag fl;
    fl.resize(boost::extents[align.shape()[0] - getRidOffRef][align.shape()[1]]);
    typedef std::vector<int32_t> TCoverage;
    TCoverage cov;
    cov.resize(align.shape()[1], 0);
    for(TAIndex i = 0; (i < ((TAIndex) align.shape()[0] - getRidOffRef)); ++i) {
      int start = 0;
      int end = -1;
      for(TAIndex j = 0; j < (TAIndex) align.shape()[1]; ++j) {
	fl[i][j] = false;
	if (align[i][j] != '-') end = j;
	else if (end == -1) start = j + 1;
      }
      for(TAIndex j = start; j<=end; ++j) {
	++cov[j];
	fl[i][j] = true;
      }
    }

    // Minimum number of aligned sequences
    int32_t covThreshold = (int32_t) (c.fractionCalled * (align.shape()[0] - getRidOffRef));
    TAIndex j = 0;
    std::vector<char> cons(align.shape()[1], '-');
    std::vector<char> qual(align.shape()[1], '#');
    int32_t qualval = 33;
    // Leading/trailing columns are skipped until the min. coverage is reached
    int32_t firstCalled = -1;
    int32_t lastCalled = -1;
    for(int32_t k = 0; k < (int32_t) cov.size(); ++k) {
      if ((cov[k] >= 1) && (cov[k] >= covThreshold)) {
	if (firstCalled == -1) firstCalled = k;
	lastCalled = k;
      }
    }
    TAIndex refRow = (TAIndex) align.shape()[0] - 1;
    for(typename TCoverage::const_iterator itCov = cov.begin(); itCov != cov.end(); ++itCov, ++j) {
      int32_t maxIdx = 4;
      bool inside = ((firstCalled != -1) && ((int32_t) j >= firstCalled) && ((int32_t) j <= lastCalled));
      if ((inside) && (*itCov >= 1)) {
	// Get consensus letter, N and other ambiguity codes do not vote
	std::vector<int32_t> count(5, 0); // ACGT-
	for(TAIndex i = 0; (i < ((TAIndex) align.shape()[0] - getRidOffRef)); ++i) {
	  if (fl[i][j]) {
	    if ((align[i][j] == 'A') || (align[i][j] == 'a')) ++count[0];
	    else if ((align[i][j] == 'C') || (align[i][j] == 'c')) ++count[1];
	    else if ((align[i][j] == 'G') || (align[i][j] == 'g')) ++count[2];
	    else if ((align[i][j] == 'T') || (align[i][j] == 't')) ++count[3];
	    else if (align[i][j] == '-') ++count[4];
	  }
	}
	int32_t maxBase = 0;
	int32_t numBest = 0;
	int32_t bestBase = 0;
	for(uint32_t i = 0; i<4; ++i) {
	  if (count[i] > maxBase) {
	    maxBase = count[i];
	    bestBase = i;
	    numBest = 1;
	  } else if ((count[i] == maxBase) && (maxBase > 0)) ++numBest;
	}
	if (count[4] > maxBase) maxIdx = 4;   // Gap needs a strict majority
	else if ((maxBase == 0) || (numBest > 1)) maxIdx = 5;  // No base call or tie between different bases
	else {
	  maxIdx = bestBase;
	  qualval = 47 + maxBase * 10 / (*itCov);
	}
      } else if ((inside) && (ignoreLast) && (align[refRow][j] != '-')) {
	// Reference position without trace coverage
	maxIdx = 5;
      }
      switch (maxIdx) {
      case 0: cons[j] = 'A'; qual[j] = (char) qualval; break;
      case 1: cons[j] = 'C'; qual[j] = (char) qualval; break;
      case 2: cons[j] = 'G'; qual[j] = (char) qualval; break;
      case 3: cons[j] = 'T'; qual[j] = (char) qualval; break;
      case 5: cons[j] = 'N'; qual[j] = '!'; break;
      default: break;
      }
    }
    gapped = std::string(cons.begin(), cons.end());
    for(uint32_t i = 0; i<cons.size(); ++i) {
      if (cons[i] != '-') {
	cs.push_back(cons[i]);
	qstr.push_back(qual[i]);
      }
    }
  }



  // Overlap of two trace profiles
  template<typename TConfig, typename TProfile>
  inline int32_t
  _validOverlapScore(TConfig const& c, TProfile const& p1, TProfile const& p2) {
    AlignConfig<true, true> alignconf;
    int32_t gs = gotohScore(p1, p2, alignconf, c.aliscore);
    if (gs < 5 * c.aliscore.match) return 0;
    boost::multi_array<char, 2> seqAlign;
    gotoh(p1, p2, seqAlign, alignconf, c.aliscore);
    int32_t numAligned = 0;
    int32_t numMatch = 0;
    for(uint32_t k = 0; k < seqAlign.shape()[1]; ++k) {
      if ((seqAlign[0][k] != '-') && (seqAlign[1][k] != '-')) {
	++numAligned;
	if (seqAlign[0][k] == seqAlign[1][k]) ++numMatch;
      }
    }
    int32_t minSize = std::min(p1.shape()[1], p2.shape()[1]);
    // At least 10% overlap
    if ((numAligned > 25) && ((double) numAligned > 0.1 * (double) minSize) && ((double) numMatch >= c.matchFraction * (double) numAligned)) return gs;
    return 0;
  }

  inline uint32_t
  _layoutFind(std::vector<uint32_t>& parent, std::vector<uint8_t>& parity, uint32_t const x) {
    // Returns the root, parity[x] is updated to the orientation relative to the root
    if (parent[x] == x) return x;
    uint32_t root = _layoutFind(parent, parity, parent[x]);
    parity[x] ^= parity[parent[x]];
    parent[x] = root;
    return root;
  }

  // Overlap layout
  template<typename TConfig, typename TSeqProfiles>
  inline void
  overlapLayout(TConfig const& c, TSeqProfiles& seq, std::vector<bool>& fwd, std::vector<bool>& keep, boost::multi_array<int32_t, 2>& pairScore) {
    typedef typename TSeqProfiles::value_type TProfile;
    uint32_t num = seq.size();
    fwd.assign(num, true);
    keep.assign(num, false);
    pairScore.resize(boost::extents[num][num]);

    // Reverse complements
    std::vector<TProfile> rev(num);
    for(uint32_t i = 0; i < num; ++i) reverseComplementProfile(seq[i], rev[i]);

    // Pairwise overlaps in both relative orientations
    typedef boost::multi_array<int32_t, 2> TScoreMat;
    TScoreMat same(boost::extents[num][num]);
    TScoreMat opp(boost::extents[num][num]);
    typedef std::pair<int32_t, std::pair<uint32_t, uint32_t> > TEdge;
    std::vector<TEdge> edges;
    for(uint32_t i = 0; i < num; ++i) {
      for(uint32_t j = 0; j < num; ++j) {
	same[i][j] = 0;
	opp[i][j] = 0;
	pairScore[i][j] = 0;
      }
    }
    for(uint32_t i = 0; i < num; ++i) {
      for(uint32_t j = i + 1; j < num; ++j) {
	same[i][j] = _validOverlapScore(c, seq[i], seq[j]);
	opp[i][j] = _validOverlapScore(c, seq[i], rev[j]);
	same[j][i] = same[i][j];
	opp[j][i] = opp[i][j];
	int32_t best = std::max(same[i][j], opp[i][j]);
	if (best > 0) edges.push_back(std::make_pair(best, std::make_pair(i, j)));
	std::cout << "." << std::flush;
      }
    }
    std::cout << std::endl;

    // Maximum spanning forest with relative orientations
    std::sort(edges.begin(), edges.end(), std::greater<TEdge>());
    std::vector<uint32_t> parent(num);
    std::vector<uint8_t> parity(num, 0);
    for(uint32_t i = 0; i < num; ++i) parent[i] = i;
    for(uint32_t e = 0; e < edges.size(); ++e) {
      uint32_t i = edges[e].second.first;
      uint32_t j = edges[e].second.second;
      uint8_t flip = (opp[i][j] > same[i][j]) ? 1 : 0;
      uint32_t ri = _layoutFind(parent, parity, i);
      uint32_t rj = _layoutFind(parent, parity, j);
      if (ri != rj) {
	parent[rj] = ri;
	parity[rj] = parity[i] ^ parity[j] ^ flip;
      }
    }

    // Largest group of connected traces
    std::vector<uint32_t> root(num);
    std::vector<uint32_t> groupSize(num, 0);
    for(uint32_t i = 0; i < num; ++i) {
      root[i] = _layoutFind(parent, parity, i);
      ++groupSize[root[i]];
    }
    uint32_t bestRoot = root[0];
    for(uint32_t i = 0; i < num; ++i) {
      if (groupSize[root[i]] > groupSize[bestRoot]) bestRoot = root[i];
    }

    // Orientation, the first trace of the group defines the forward strand
    uint8_t refParity = 0;
    for(uint32_t i = 0; i < num; ++i) {
      if (root[i] == bestRoot) {
	refParity = parity[i];
	break;
      }
    }
    for(uint32_t i = 0; i < num; ++i) {
      keep[i] = (root[i] == bestRoot);
      if (parity[i] != refParity) {
	fwd[i] = false;
	seq[i] = rev[i];
      }
    }

    // Overlap scores consistent with the layout
    for(uint32_t i = 0; i < num; ++i) {
      for(uint32_t j = 0; j < num; ++j) {
	if ((i != j) && (keep[i]) && (keep[j])) pairScore[i][j] = (fwd[i] == fwd[j]) ? same[i][j] : opp[i][j];
      }
    }
  }

  template<typename TConfig, typename TSeqProfiles, typename TAlign>
  inline void
  msa(TConfig const& c, TSeqProfiles const& sps, boost::multi_array<int32_t, 2> const& pairScore, TAlign& align, std::vector<uint32_t>& seqidx) {
    typedef typename TSeqProfiles::value_type TProfile;
    
    // Compute distance matrix
    typedef boost::multi_array<int32_t, 2> TDistArray;
    typedef typename TDistArray::index TDIndex;
    TDIndex num = sps.size();
    TDistArray d(boost::extents[2*num+1][2*num+1]);
    for (TDIndex i = 0; i<(2*num+1); ++i) 
      for (TDIndex j = i+1; j<(2*num+1); ++j) 
	d[i][j]=-1;
    if (pairScore.shape()[0] == (std::size_t) num) {
      // Use the validated overlap scores
      for (TDIndex i = 0; i < num; ++i)
	for (TDIndex j = i+1; j < num; ++j) d[i][j] = pairScore[i][j];
    } else distanceMatrix(c, sps, d);

    // UPGMA
    typedef boost::multi_array<int, 2> TPhylogeny;
    TPhylogeny p(boost::extents[2*num+1][3]);
    for(TDIndex i = 0; i<(2*num+1); ++i) 
      for (TDIndex j = 0; j<3; ++j) p[i][j] = -1;
    TDIndex root = upgma(d, p, num);

    // Debug guide tree
    //std::cerr << "Phylogeny" << std::endl;
    //std::cerr << "#Sequences: " << sps.size() << std::endl;
    //std::cerr << "Root: " << root << std::endl;
    //std::cerr << "Node:Parent\tLeftChild\tRightChild" << std::endl;
    //for(TDIndex i = 0; i<(2*num+1); ++i) {
    //std::cerr << i << ':' << '\t';
    //for (TDIndex j = 0; j<3; ++j) {
    //std::cerr << p[i][j] << '\t';
    //}
    //std::cerr << std::endl;
    //}
    
    // Progressive Alignment
    TProfile prof;
    palign(c, sps, p, root, align, prof, seqidx);
  }

}

#endif
