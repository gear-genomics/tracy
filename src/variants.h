#ifndef VARIANTS_H
#define VARIANTS_H

#include <htslib/sam.h>
#include <htslib/vcf.h>

namespace tracy {

  struct Variant {
    int32_t pos;
    int32_t basenum;
    int32_t gt;
    int32_t anchorSnvCount;
    char anchorSnvAlt;
    bool lowconf;
    std::string chr;
    std::string ref;
    std::string alt;
    std::string id;
    
    Variant(int32_t const p, int32_t const bc, int32_t const g, std::string const& c, std::string const& r, std::string const& a) : pos(p), basenum(bc), gt(g), anchorSnvCount(0), anchorSnvAlt(0), lowconf(false), chr(c), ref(r), alt(a), id(".") {}

    bool operator<(const Variant& var2) const {
      return ((chr < var2.chr) || ((chr == var2.chr) && (pos < var2.pos)) || ((chr == var2.chr) && (pos == var2.pos) && (basenum < var2.basenum)));
    }
  };

  inline bool
  strInclN(std::string const& ref) {
    for(uint32_t i = 0; i < ref.size(); ++i) {
      if ((ref[i] == 'n') || (ref[i] == 'N')) return true;
    }
    return false;
  }

  
  inline void
  insertVariant(std::vector<Variant>& var, int32_t const pos, int32_t const bc, int32_t const gt, std::string const& chr, std::string const& ref, std::string const& alt, char const anchorSnvAlt = 0) {
    // Search existing variant
    int32_t idx = -1;
    for(uint32_t i = 0; i < var.size(); ++i) {
      if ((var[i].pos == pos) && (var[i].chr == chr) && (var[i].ref == ref) && (var[i].alt == alt)) {
	idx = i;
	break;
      }
    }
    if (idx != -1) {
      // Update GT, homozygous variant
      var[idx].gt += 1;
      if ((anchorSnvAlt) && ((var[idx].anchorSnvCount == 0) || (var[idx].anchorSnvAlt == anchorSnvAlt))) {
	var[idx].anchorSnvAlt = anchorSnvAlt;
	var[idx].anchorSnvCount += 1;
      }
    } else {
      if (pos > 0) {
	// Insert variant
	if (!strInclN(ref)) {
	  var.push_back(Variant(pos, bc, gt, chr, ref, alt));
	  if (anchorSnvAlt) {
	    var.back().anchorSnvAlt = anchorSnvAlt;
	    var.back().anchorSnvCount = 1;
	  }
	}
      }
    }
  }

  
  // Complex variants
  inline void
  mergeComplexVariants(std::vector<Variant>& var) {
    for(uint32_t i = 0; i < var.size(); ++i) {
      if ((var[i].anchorSnvCount > 0) && (var[i].anchorSnvCount == var[i].gt) && (!var[i].ref.empty()) && (!var[i].alt.empty())) {
	for(uint32_t k = 0; k < var.size(); ++k) {
	  if ((k != i) && (var[k].pos == var[i].pos) && (var[k].chr == var[i].chr) && (var[k].ref.size() == 1) && (var[k].alt.size() == 1) && (var[k].ref[0] == var[i].ref[0]) && (var[k].alt[0] == var[i].anchorSnvAlt)) {
	    if (var[k].gt == var[i].gt) {
	      var[i].alt[0] = var[i].anchorSnvAlt;
	      var[i].anchorSnvCount = 0;
	      var.erase(var.begin() + k);
	      if (k < i) --i;
	    }
	    break;
	  }
	}
      }
    }
  }

  // Left-align an indel within the reference slice
  inline void
  _leftAlignVariant(ReferenceSlice const& rs, int32_t maxShift, int32_t& pos, int32_t& basenum, std::string& ref, std::string& alt) {
    if ((ref.size() == 1) && (alt.size() == 1)) return;
    while ((maxShift > 0) && (!ref.empty()) && (!alt.empty()) && (ref[ref.size() - 1] == alt[alt.size() - 1])) {
      int32_t prev = pos - (int32_t) rs.pos - 2;
      if ((ref.size() == 1) || (alt.size() == 1)) {
	if ((prev < 0) || (prev >= (int32_t) rs.refslice.size())) break;
	char pc = rs.refslice[prev];
	if ((pc != 'A') && (pc != 'C') && (pc != 'G') && (pc != 'T')) break;
	ref.erase(ref.size() - 1);
	alt.erase(alt.size() - 1);
	ref.insert(ref.begin(), pc);
	alt.insert(alt.begin(), pc);
	--pos;
	--maxShift;
	if (basenum > 1) --basenum;
      } else {
	// Trailing base shared by a complex allele
	ref.erase(ref.size() - 1);
	alt.erase(alt.size() - 1);
      }
    }
  }

  // Alignment row 0 is the trace allele, row 1 is the entire (forward) reference slice
  template<typename TAlign>
  inline void
  callVariants(TAlign const& align, ReferenceSlice const& rs, std::vector<Variant>& var) {
    int32_t ncol = align.shape()[1];

    // Number of reference bases left of each alignment column
    std::vector<int32_t> refCum(ncol + 1, 0);
    for(int32_t j = 0; j < ncol; ++j) refCum[j+1] = refCum[j] + ((align[1][j] != '-') ? 1 : 0);
    int32_t totalRef = refCum[ncol];
    
    // Get leading and trailing gaps
    int32_t viStart = -1;
    int32_t viEnd = -1;
    for(int32_t j = 0; j < ncol; ++j) {
      if (align[0][j] != '-') {
	if (viStart == -1) viStart = j;
	viEnd = j;
      }
    }
    if (viStart < 0) return;

    // Call variants
    std::vector<Variant> local;
    int32_t vi = 0;
    bool pendingSnv = false;
    int32_t pendingCol = -1;
    Variant snv(0, 0, 1, rs.chr, "", "");
    int32_t j = viStart;
    while (j <= viEnd) {
      bool gapTrace = (align[0][j] == '-');
      bool gapRef = (align[1][j] == '-');
      if ((!gapTrace) && (!gapRef)) {
	// Aligned column
	++vi;
	if (pendingSnv) {
	  local.push_back(snv);
	  pendingSnv = false;
	}
	if (align[0][j] != align[1][j]) {
	  snv = Variant(rs.pos + refCum[j+1], vi, 1, rs.chr, std::string(1, align[1][j]), std::string(1, align[0][j]));
	  pendingSnv = true;
	  pendingCol = j;
	}
	++j;
      } else {
	// InDel run
	int32_t jend = j;
	while ((jend + 1 <= viEnd) && ((align[0][jend+1] == '-') == gapTrace) && ((align[1][jend+1] == '-') == gapRef)) ++jend;
	std::string inserted;
	std::string deleted;
	for(int32_t k = j; k <= jend; ++k) {
	  if (gapTrace) deleted.append(1, align[1][k]);
	  else inserted.append(1, align[0][k]);
	}
	if (!gapTrace) vi += inserted.size();

	// Trace overhanging the reference end is not an insertion
	bool overhangLeft = false;
	bool overhangRight = false;
	if (!gapTrace) {
	  int32_t flankLimit = std::min((int32_t) inserted.size(), 10);
	  if (refCum[j] < flankLimit) overhangLeft = true;
	  else if ((totalRef - refCum[jend+1]) < flankLimit) overhangRight = true;
	}
	if ((overhangLeft) || (overhangRight)) {
	  std::cerr << "Warning: " << inserted.size() << "bp of the trace extend beyond the reference " << (overhangLeft ? "start" : "end") << ", no insertion is called there and variants within the first/last 10bp of the reference may be missed." << std::endl;
	}
	if (overhangLeft) {
	  // Everything left of the overhang is a chance alignment
	  local.clear();
	  pendingSnv = false;
	} else if (overhangRight) {
	  // Everything right of the overhang is a chance alignment
	  break;
	} else {
	  // Anchor base
	  std::string anchorRef;
	  std::string anchorAlt;
	  int32_t anchorPos = rs.pos + refCum[j];
	  // A mismatch directly before the InDel is remembered, see mergeComplexVariants
	  char anchorSnvAlt = 0;
	  if ((pendingSnv) && (pendingCol == j - 1)) {
	    char ac = snv.alt[0];
	    if ((ac == 'A') || (ac == 'C') || (ac == 'G') || (ac == 'T')) anchorSnvAlt = ac;
	  }
	  if (pendingSnv) {
	    local.push_back(snv);
	    pendingSnv = false;
	  }
	  if (refCum[j] > 0) {
	    char rc = rs.refslice[refCum[j] - 1];
	    anchorRef = std::string(1, rc);
	    anchorAlt = anchorRef;
	  }
	  // The InDel is only shifted across columns where the trace matches the reference
	  int32_t maxShift = 0;
	  for(int32_t k = j - 1; ((k >= viStart) && (align[0][k] != '-') && (align[1][k] != '-') && (align[0][k] == align[1][k])); --k) ++maxShift;
	  if (maxShift > 0) --maxShift;  // The new anchor base is a matching column, too
	  if ((!anchorRef.empty()) && (refCum[j] <= (int32_t) rs.refslice.size())) {
	    std::string ref = anchorRef + deleted;
	    std::string alt = anchorAlt + inserted;
	    int32_t pos = anchorPos;
	    // Trace position: anchor base for deletions, last inserted base for insertions
	    int32_t basenum = vi;
	    _leftAlignVariant(rs, maxShift, pos, basenum, ref, alt);
	    if ((!ref.empty()) && (!alt.empty())) {
	      local.push_back(Variant(pos, basenum, 1, rs.chr, ref, alt));
	      local.back().anchorSnvAlt = anchorSnvAlt;
	    }
	  }
	}
	j = jend + 1;
      }
    }
    if (pendingSnv) local.push_back(snv);

    // Insert variants
    for(uint32_t i = 0; i < local.size(); ++i) insertVariant(var, local[i].pos, local[i].basenum, 1, local[i].chr, local[i].ref, local[i].alt, local[i].anchorSnvAlt);
  }


  inline std::string
  variantType(std::string const& ref, std::string const& alt) {
    if ((ref.size() == 1) && (alt.size() == 1)) {
      return "SNV";
    } else {
      if ((!ref.empty()) && (!alt.empty()) && (ref[0] != alt[0])) return "Complex";
      else if (ref.size() > alt.size()) return "Deletion";
      else if (ref.size() < alt.size()) return "Insertion";
      else return "Complex";
    }
  }
  

  template<typename TConfig>
  inline bool
  vcfOutput(TConfig const& c, BaseCalls const& bc, std::vector<Variant> const& var, ReferenceSlice const& rs) {
    // Output file name
    std::string outfile = c.outprefix + ".bcf";
    
    // Output all structural variants
    htsFile *fp = hts_open(outfile.c_str(), "wb");
    if (fp == NULL) {
      std::cerr << "Output file cannot be created: " << outfile << std::endl;
      return false;
    }
    bcf_hdr_t *hdr = bcf_hdr_init("w");

    // Print vcf header
    boost::posix_time::ptime now = boost::posix_time::second_clock::local_time();
    boost::gregorian::date today = now.date();
    std::string datestr("##fileDate=");
    datestr += boost::gregorian::to_iso_string(today);
    bcf_hdr_append(hdr, datestr.c_str());
    bcf_hdr_append(hdr, "##FILTER=<ID=LowQual,Description=\"Low quality variant call.\">");
    bcf_hdr_append(hdr, "##FILTER=<ID=DecompFailed,Description=\"Variant failed decomposition.\">");
    bcf_hdr_append(hdr, "##INFO=<ID=BASEPOS,Number=1,Type=Integer,Description=\"Basecall position in trace\">");
    bcf_hdr_append(hdr, "##INFO=<ID=SIGNALPOS,Number=1,Type=Integer,Description=\"Trace signal position\">");
    bcf_hdr_append(hdr, "##INFO=<ID=TYPE,Number=1,Type=String,Description=\"Variant type\">");
    bcf_hdr_append(hdr, "##INFO=<ID=METHOD,Number=1,Type=String,Description=\"Type of approach used to detect variant\">");
    bcf_hdr_append(hdr, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">");
    bcf_hdr_append(hdr, "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">");

    // Add reference
    std::string refloc("##reference=");
    refloc += c.genome.filename().string();
    bcf_hdr_append(hdr, refloc.c_str());

    // Add contig info
    if (rs.filetype) {
      std::string refname("##contig=<ID=");
      refname += rs.chr + ",length=" + boost::lexical_cast<std::string>(rs.refslice.size()) + ">";
      bcf_hdr_append(hdr, refname.c_str());
    } else {
      faidx_t* fai = fai_load(c.genome.string().c_str());
      if (fai == NULL) {
	std::cerr << "Reference genome cannot be loaded!" << std::endl;
	bcf_hdr_destroy(hdr);
	hts_close(fp);
	return false;
      }
      for(int32_t refIndex = 0; refIndex < faidx_nseq(fai); ++refIndex) {
	std::string seqname(faidx_iseq(fai, refIndex));
        uint32_t seqlen = faidx_seq_len(fai, seqname.c_str());
	std::string refname("##contig=<ID=");
	refname += seqname + ",length=" + boost::lexical_cast<std::string>(seqlen) + ">";
	bcf_hdr_append(hdr, refname.c_str());
      }
      fai_destroy(fai);
    }
    
    // Add samples
    std::string sampleName = "sample";
    bcf_hdr_add_sample(hdr, sampleName.c_str());
    bcf_hdr_add_sample(hdr, NULL);
    if (bcf_hdr_write(fp, hdr) != 0) {
      std::cerr << "Error writing BCF header: " << outfile << std::endl;
      bcf_hdr_destroy(hdr);
      hts_close(fp);
      return false;
    }

    if (!var.empty()) {
      // Genotype arrays
      int32_t *gts = (int*) malloc(bcf_hdr_nsamples(hdr) * 2 * sizeof(int));
      int32_t *gqval = (int*) malloc(bcf_hdr_nsamples(hdr) * sizeof(int));
    
      // Iterate all structural variants
      bcf1_t *rec = bcf_init();
      for(uint32_t i = 0; i < var.size(); ++i) {

	// Output main vcf fields
	rec->rid = bcf_hdr_name2id(hdr, var[i].chr.c_str());
	rec->pos = var[i].pos - 1;
	uint32_t qidx = rs.forward ? (c.trimLeft + var[i].basenum - 1) : (bc.primary.size() - (c.trimRight + var[i].basenum));
	// For ALT alleles with Ns set quality to 0
	if (strInclN(var[i].alt)) rec->qual = 0;
	else rec->qual = (int) bc.estQual[qidx];
	std::string id(var[i].id);
	bcf_update_id(hdr, rec, id.c_str());
	std::string alleles = var[i].ref + "," + var[i].alt;
	bcf_update_alleles_str(hdr, rec, alleles.c_str());
	int32_t tmpi = bcf_hdr_id2int(hdr, BCF_DT_ID, "PASS");
	if (rec->qual < c.qualCut) tmpi = bcf_hdr_id2int(hdr, BCF_DT_ID, "LowQual");
	else if (var[i].lowconf) tmpi = bcf_hdr_id2int(hdr, BCF_DT_ID, "DecompFailed");
	bcf_update_filter(hdr, rec, &tmpi, 1);
      
	// Add INFO fields
	std::string vartype = variantType(var[i].ref, var[i].alt);
	bcf_update_info_string(hdr, rec, "TYPE", vartype.c_str());
	std::string tracyVersion("EMBL.TRACYv");
	tracyVersion += tracyVersionNumber;
	bcf_update_info_string(hdr,rec, "METHOD", tracyVersion.c_str());
	if (rs.forward) tmpi = c.trimLeft + var[i].basenum;
	else tmpi = bc.primary.size() - (c.trimRight + var[i].basenum) + 1;
	bcf_update_info_int32(hdr, rec, "BASEPOS", &tmpi, 1);
	if (rs.forward) tmpi = bc.bcPos[c.trimLeft + var[i].basenum - 1] + 1;
	else tmpi = bc.bcPos[bc.primary.size() - (c.trimRight + var[i].basenum)] + 1;
	bcf_update_info_int32(hdr, rec, "SIGNALPOS", &tmpi, 1);
	
	// Add genotyping information
	if (var[i].gt == 0) {
	  gts[0] = bcf_gt_unphased(0);
	  gts[1] = bcf_gt_unphased(0);
	} else if (var[i].gt == 1) {
	  gts[0] = bcf_gt_unphased(0);
	  gts[1] = bcf_gt_unphased(1);
	} else if (var[i].gt == 2) {
	  gts[0] = bcf_gt_unphased(1);
	  gts[1] = bcf_gt_unphased(1);
	} else {
	  gts[0] = bcf_gt_missing;
	  gts[1] = bcf_gt_missing;
	}
	gqval[0] = (int) bc.estQual[qidx];
	bcf_update_genotypes(hdr, rec, gts, bcf_hdr_nsamples(hdr) * 2);
	bcf_update_format_int32(hdr, rec, "GQ", gqval, bcf_hdr_nsamples(hdr));

	// Write record
	bcf_write1(fp, hdr, rec);
	bcf_clear1(rec);
      }
      bcf_destroy1(rec);
    
      // Clean-up
      free(gts);
      free(gqval);
    }
    // Close VCF file
    bcf_hdr_destroy(hdr);
    hts_close(fp);
  
    // Build index
    bcf_index_build(outfile.c_str(), 14);
    return true;
  }


}

#endif
