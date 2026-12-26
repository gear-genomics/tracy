#ifndef INDEX_H
#define INDEX_H


#include <fstream>
#include <iomanip>

#include <boost/dynamic_bitset.hpp>
#include <boost/program_options/cmdline.hpp>
#include <boost/program_options/options_description.hpp>
#include <boost/program_options/parsers.hpp>
#include <boost/program_options/variables_map.hpp>
#include <boost/date_time/posix_time/posix_time.hpp>
#include <boost/date_time/gregorian/gregorian.hpp>
#include <boost/iostreams/stream.hpp>
#include <boost/iostreams/stream_buffer.hpp>
#include <boost/iostreams/device/file.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/filter/zlib.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/filesystem.hpp>
#include <random>
#include <htslib/faidx.h>

#include "abif.h"
#include "dnafm.h"


namespace tracy
{

  struct IndexConfig {
    boost::filesystem::path genome;
    boost::filesystem::path outfile;
  };

  // Test of the FM index
  inline int indexSelfTest() {
    std::mt19937_64 rng(42);
    uint64_t numQueries = 0;
    uint64_t numFail = 0;
    static const uint32_t sizes[] = {0, 1, 2, 3, 7, 31, 32, 33, 100, 383, 384, 385, 767, 768, 769, 1000, 5000, 20000};
    std::string tmp = (boost::filesystem::temp_directory_path() / boost::filesystem::unique_path("tracy-selftest-%%%%%%%%.fmi")).string();
    uint32_t round = 0;
    for(uint32_t si = 0; si < sizeof(sizes) / sizeof(sizes[0]); ++si) {
      for(uint32_t variant = 0; variant < 6; ++variant, ++round) {
	// Random text with repeats, N runs, separators and low-complexity stretches
	std::string text;
	uint32_t sigma = (variant == 4) ? 1 : ((variant == 5) ? 2 : 4);
	while (text.size() < sizes[si]) {
	  uint32_t u = rng() % 100;
	  if ((variant >= 1) && (u < 3)) text.append(1 + rng() % 20, "N\nRn"[rng() % 4]);
	  else if ((variant >= 2) && (u < 8) && (text.size() > 5)) {
	    std::size_t from = rng() % text.size();
	    std::string piece = text.substr(from, 1 + rng() % 60);
	    for(uint32_t c = 0; c < 1 + rng() % 4; ++c) text += piece;
	  } else text.push_back("ACGT"[rng() % sigma]);
	}
	text.resize(sizes[si]);
	DnaFM fm;
	std::string copy(text);
	uint32_t saRate = (round % 3 == 0) ? 32 : (1 + rng() % 50);
	if (!fm.build(copy, saRate, (round % 4 == 1), round)) { ++numFail; continue; }
	if (round % 2 == 0) {
	  // Round trip through a file
	  if ((!fm.save(tmp)) || (!fm.open(tmp)) || (!fm.verify()) || (fm.tag() != round)) { ++numFail; continue; }
	}
	if (fm.textSize() != text.size()) ++numFail;
	DnaFM::THits hits;
	for(uint32_t q = 0; q < 400; ++q) {
	  std::string pat;
	  uint32_t k = 1 + rng() % 24;
	  if ((q % 3 == 0) || (text.empty())) {
	    for(uint32_t i = 0; i < k; ++i) pat.push_back("ACGT"[rng() % sigma]);
	  } else {
	    pat = text.substr(rng() % text.size(), k);
	    if (q % 3 == 1) pat[rng() % pat.size()] = "ACGTN"[rng() % 5];
	  }
	  std::vector<uint64_t> expected;
	  if (pat.find_first_not_of("ACGT") == std::string::npos) {
	    for(std::size_t p = text.find(pat); p != std::string::npos; p = text.find(pat, p + 1)) expected.push_back(p);
	  }
	  ++numQueries;
	  uint64_t occs = fm.count(pat.begin(), pat.end());
	  fm.locate(pat.begin(), pat.end(), hits);
	  std::sort(hits.begin(), hits.end());
	  if ((occs != expected.size()) || (hits != expected)) ++numFail;
	}
	fm.close();
      }
    }
    boost::filesystem::remove(tmp);
    std::cout << "FM index self-test: " << numQueries << " queries, " << numFail << " failures" << std::endl;
    return numFail ? 1 : 0;
  }

  int index(int argc, char** argv) {
    IndexConfig c;
  
    // Parameter
    boost::program_options::options_description generic("Generic options");
    generic.add_options()
      ("help,?", "show help message")
      ("output,o", boost::program_options::value<boost::filesystem::path>(&c.outfile)->default_value("genome.fmi"), "output file")
      ("force,f", "rebuild an existing index")
      ;
    
    boost::program_options::options_description hidden("Hidden options");
    hidden.add_options()
      ("input-file", boost::program_options::value<boost::filesystem::path>(&c.genome), "bgzipped genome file")
      ;
    
    boost::program_options::positional_options_description pos_args;
    pos_args.add("input-file", -1);
    
    boost::program_options::options_description cmdline_options;
    cmdline_options.add(generic).add(hidden);
    boost::program_options::options_description visible_options;
    visible_options.add(generic);
    boost::program_options::variables_map vm;
    boost::program_options::store(boost::program_options::command_line_parser(argc, argv).options(cmdline_options).positional(pos_args).run(), vm);
    boost::program_options::notify(vm);
    
    // Check command line arguments
    if ((vm.count("help")) || (!vm.count("input-file"))) {
      std::cout << "Usage: tracy " << argv[0] << " [OPTIONS] genome.fa.gz" << std::endl;
      std::cout << visible_options << "\n";
      if (vm.count("help")) return 0;
      return -1;
    }

    // Set default output
    boost::filesystem::path expectedIndex = c.genome.parent_path() / boost::filesystem::path(c.genome.stem().string() + ".fmi");
    if (vm["output"].defaulted()) c.outfile = expectedIndex;
    else if (c.outfile.filename() != expectedIndex.filename()) {
      std::cerr << "Warning: tracy expects the index of " << c.genome.filename().string() << " next to the genome as " << expectedIndex.filename().string() << ", " << c.outfile.filename().string() << " will not be found." << std::endl;
    }
    bool forceRebuild = (vm.count("force") > 0);

    // Show cmd
    boost::posix_time::ptime now = boost::posix_time::second_clock::local_time();
    std::cout << '[' << boost::posix_time::to_simple_string(now) << "] ";
    std::cout << "tracy ";
    for(int i=0; i<argc; ++i) { std::cout << argv[i] << ' '; }
    std::cout << std::endl;
    
    // Reference index
    DnaFM fm_index;
    
    // What kind of reference?
    std::ifstream ifile(c.genome.string().c_str(), std::ios::binary | std::ios::in);
    if (ifile.is_open()) {
      char fcode[4];
      ifile.seekg(0);
      ifile.read(fcode, 4);
      if (((uint8_t)fcode[0] == (uint8_t)0x1f) && ((uint8_t)fcode[1] == (uint8_t)0x8b)) {
	std::string index_file = c.outfile.string();
	
	// Load FM index
	now = boost::posix_time::second_clock::local_time();
	bool haveIndex = ((!forceRebuild) && (boost::filesystem::exists(index_file)));
	if (haveIndex) {
	  if ((!fm_index.open(index_file)) || (!fm_index.verify())) {
	    std::cerr << "Warning: The existing index is damaged or has an unknown data format, the index is rebuilt." << std::endl;
	    haveIndex = false;
	  }
	}
	if (haveIndex) {
	  faidx_t* fai = fai_load(c.genome.string().c_str());
	  if (fai != NULL) {
	    uint64_t genomeSize = 0;
	    std::vector<uint64_t> faiLens;
	    for(int32_t refIndex = 0; refIndex < faidx_nseq(fai); ++refIndex) {
	      faiLens.push_back((uint64_t) faidx_seq_len(fai, faidx_iseq(fai, refIndex)));
	      genomeSize += faiLens.back() + 1;
	    }
	    fai_destroy(fai);
	    if ((fm_index.textSize() != genomeSize) || (fm_index.tag() != DnaFM::lengthsTag(faiLens))) {
	      std::cerr << "Warning: The existing index does not match the genome, the index is rebuilt." << std::endl;
	      haveIndex = false;
	    }
	  }
	}
	if (haveIndex) {
	  std::cout << '[' << boost::posix_time::to_simple_string(now) << "] " << "Index " << index_file << " exists already, use --force to rebuild it." << std::endl;
	} else {
	  fm_index.close();
	  std::cout << '[' << boost::posix_time::to_simple_string(now) << "] " << "Prepare FM-Index" << std::endl;
	  std::string tmp_file = DnaFM::tempName(index_file);
	  if (!_outputWritable(tmp_file)) return -1;

	  // Load genome
	  std::string text;
	  boost::system::error_code fsec;
	  uint64_t gzsize = boost::filesystem::file_size(c.genome, fsec);
	  if (!fsec) text.reserve(4 * gzsize);
	  bool firstSeq = true;
	  std::vector<uint64_t> chrLens;
	  uint64_t chrStart = 0;
	  std::ifstream file(c.genome.string().c_str(), std::ios_base::in | std::ios_base::binary);
	  boost::iostreams::filtering_streambuf<boost::iostreams::input> dataIn;
	  dataIn.push(boost::iostreams::gzip_decompressor());
	  dataIn.push(file);
	  std::istream instream(&dataIn);
	  std::string line;
	  while(std::getline(instream, line)) {
	    if ((!line.empty()) && (line[0] == '>')) {
	      if ((!firstSeq) && (text.size() > chrStart)) {
		chrLens.push_back(text.size() - chrStart);
		text.push_back('\n');
		chrStart = text.size();
	      }
	      firstSeq = false;
	    } else {
	      if ((!line.empty()) && (line[line.size() - 1] == '\r')) line.erase(line.size() - 1);
	      boost::to_upper(line);
	      text.append(line);
	    }
	  }
	  if (text.size() > chrStart) {
	    chrLens.push_back(text.size() - chrStart);
	    text.push_back('\n');
	  }
	  bool readError = instream.bad();
	  file.close();
	  if ((readError) || (text.empty())) {
	    std::cerr << "Error: " << c.genome.string() << " cannot be read or contains no sequence!" << std::endl;
	    return -1;
	  }
	  faidx_t* faiCheck = fai_load(c.genome.string().c_str());
	  if (faiCheck == NULL) {
	    std::cerr << "Error: " << c.genome.string() << " cannot be indexed with faidx, please compress the genome with bgzip." << std::endl;
	    return -1;
	  }
	  bool faiMatch = ((std::size_t) faidx_nseq(faiCheck) == chrLens.size());
	  for(int32_t refIndex = 0; ((faiMatch) && (refIndex < faidx_nseq(faiCheck))); ++refIndex) {
	    if ((uint64_t) faidx_seq_len(faiCheck, faidx_iseq(faiCheck, refIndex)) != chrLens[refIndex]) faiMatch = false;
	  }
	  fai_destroy(faiCheck);
	  if (!faiMatch) {
	    std::cerr << "Error: " << c.genome.string() << " does not match its FASTA index (.fai). The file is truncated or the .fai is outdated, please delete the .fai and .gzi files and retry." << std::endl;
	    return -1;
	  }
	  uint64_t textSize = text.size();

	  // Probes to check the index after it was written
	  uint32_t probeLen = 32;
	  std::vector<std::pair<uint64_t, std::string> > probes;
	  if (textSize > probeLen) {
	    uint64_t step = (textSize - probeLen) / 2000 + 1;
	    for(uint64_t p = 0; p + probeLen <= textSize; p += step) {
	      std::string pr = text.substr(p, probeLen);
	      if (pr.find_first_not_of("ACGT") == std::string::npos) probes.push_back(std::make_pair(p, pr));
	    }
	  }
	  
	  now = boost::posix_time::second_clock::local_time();
	  std::cout << '[' << boost::posix_time::to_simple_string(now) << "] " << "Create FM-Index" << std::endl;
	  
	  // Build index
	  bool built = false;
	  try {
	    built = fm_index.build(text, 32, false, DnaFM::lengthsTag(chrLens));
	  } catch (std::bad_alloc const&) {
	    std::cerr << "Error: Out of memory, indexing this genome requires about " << (textSize * ((textSize < 4000000000ULL) ? 8 : 16)) / 1000000000ULL + 1 << " GB of main memory." << std::endl;
	    return -1;
	  }
	  if (!built) {
	    std::cerr << "Error: Index construction failed!" << std::endl;
	    return -1;
	  }
	  if (!fm_index.write(tmp_file)) {
	    std::cerr << "Error: Index file cannot be written: " << tmp_file << std::endl;
	    return -1;
	  }

	  // Verify
	  now = boost::posix_time::second_clock::local_time();
	  std::cout << '[' << boost::posix_time::to_simple_string(now) << "] " << "Verify FM-Index" << std::endl;
	  fm_index.close();
	  bool valid = ((fm_index.open(tmp_file)) && (fm_index.verify()) && (fm_index.textSize() == textSize));
	  DnaFM::THits locations;
	  for(uint32_t i = 0; ((valid) && (i < probes.size())); ++i) {
	    uint64_t occs = fm_index.count(probes[i].second.begin(), probes[i].second.end());
	    if ((occs == 0) || ((occs < 1000) && ((fm_index.locate(probes[i].second.begin(), probes[i].second.end(), locations) != occs) || (std::find(locations.begin(), locations.end(), probes[i].first) == locations.end())))) valid = false;
	  }
	  fm_index.close();
	  if (!valid) {
	    std::cerr << "Error: The written index failed the verification: " << tmp_file << std::endl;
	    boost::filesystem::remove(tmp_file);
	    return -1;
	  }
	  if (!DnaFM::commit(tmp_file, index_file)) {
	    std::cerr << "Error: Index file cannot be written: " << index_file << std::endl;
	    return -1;
	  }
	  if (boost::filesystem::exists(index_file.substr(0, index_file.size() - 4) + ".fm9")) std::cout << "Note: index files in the former data format (.fm9, .fm9_check) are no longer used and can be deleted." << std::endl;
	}
      } else {
	ifile.close();
	std::cerr << "Error: Please compress " << c.genome.string() << " with bgzip." << std::endl;
	return -1;
      }
      ifile.close();
    } else {
      std::cerr << "Error: " << c.genome.string() << " cannot be opened!" << std::endl;
      return -1;
    }
    now = boost::posix_time::second_clock::local_time();
    std::cout << '[' << boost::posix_time::to_simple_string(now) << "] " << "Done." << std::endl;
    
    return 0;
  }

}

#endif
