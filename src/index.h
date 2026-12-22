#ifndef INDEX_H
#define INDEX_H

#include <sdsl/suffix_arrays.hpp>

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
#include <htslib/faidx.h>

using namespace sdsl;

namespace tracy
{

  struct IndexConfig {
    boost::filesystem::path genome;
    boost::filesystem::path outfile;
  };

  int index(int argc, char** argv) {
    IndexConfig c;
  
    // Parameter
    boost::program_options::options_description generic("Generic options");
    generic.add_options()
      ("help,?", "show help message")
      ("output,o", boost::program_options::value<boost::filesystem::path>(&c.outfile)->default_value("genome.fm9"), "output file")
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
    boost::filesystem::path expectedIndex = c.genome.parent_path() / boost::filesystem::path(c.genome.stem().string() + ".fm9");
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
    csa_wt<> fm_index;
    
    // What kind of reference?
    std::ifstream ifile(c.genome.string().c_str(), std::ios::binary | std::ios::in);
    if (ifile.is_open()) {
      char fcode[4];
      ifile.seekg(0);
      ifile.read(fcode, 4);
      if (((uint8_t)fcode[0] == (uint8_t)0x1f) && ((uint8_t)fcode[1] == (uint8_t)0x8b)) {
	boost::filesystem::path dumpfile(c.outfile.string() + ".dump");
	std::string index_file = c.outfile.string();
	
	// Load FM index and check that it belongs to this genome
	now = boost::posix_time::second_clock::local_time();
	bool haveIndex = ((!forceRebuild) && (load_from_checked_file(fm_index, index_file)));
	if (haveIndex) {
	  faidx_t* fai = fai_load(c.genome.string().c_str());
	  if (fai != NULL) {
	    uint64_t genomeSize = 1;
	    for(int32_t refIndex = 0; refIndex < faidx_nseq(fai); ++refIndex) genomeSize += (uint64_t) faidx_seq_len(fai, faidx_iseq(fai, refIndex)) + 1;
	    fai_destroy(fai);
	    if ((uint64_t) fm_index.size() != genomeSize) {
	      std::cerr << "Warning: The existing index does not match the genome, the index is rebuilt." << std::endl;
	      haveIndex = false;
	    }
	  }
	}
	if (haveIndex) {
	  std::cout << '[' << boost::posix_time::to_simple_string(now) << "] " << "Index " << index_file << " exists already, use --force to rebuild it." << std::endl;
	} else {
	  std::cout << '[' << boost::posix_time::to_simple_string(now) << "] " << "Prepare FM-Index" << std::endl;
	  // Dump fasta
	  bool firstSeq = true;
	  std::ofstream tmpout(dumpfile.string().c_str());
	  if (!tmpout.good()) {
	    std::cerr << "Error: Index output cannot be created: " << dumpfile.string() << std::endl;
	    return -1;
	  }
	  std::ifstream file(c.genome.string().c_str(), std::ios_base::in | std::ios_base::binary);
	  boost::iostreams::filtering_streambuf<boost::iostreams::input> dataIn;
	  dataIn.push(boost::iostreams::gzip_decompressor());
	  dataIn.push(file);
	  std::istream instream(&dataIn);
	  std::string line;
	  while(std::getline(instream, line)) {
	    if ((!line.empty()) && (line[0] == '>')) {
	      if (!firstSeq) tmpout << std::endl;
	      else firstSeq = false;
	    } else {
	      if ((!line.empty()) && (line[line.size() - 1] == '\r')) line.erase(line.size() - 1);
	      tmpout << boost::to_upper_copy(line);
	    }
	  }
	  tmpout << std::endl;
	  file.close();
	  tmpout.close();
	  if (!tmpout.good()) {
	    std::cerr << "Error: Writing the index input failed: " << dumpfile.string() << std::endl;
	    boost::filesystem::remove(dumpfile);
	    return -1;
	  }
	  
	  now = boost::posix_time::second_clock::local_time();
	  std::cout << '[' << boost::posix_time::to_simple_string(now) << "] " << "Create FM-Index" << std::endl;
	  
	  // Build index
	  construct(fm_index, dumpfile.string().c_str(), 1);
	  bool stored = store_to_checked_file(fm_index, index_file);
	  boost::filesystem::remove(dumpfile);
	  if (!stored) {
	    std::cerr << "Error: Index file cannot be written: " << index_file << std::endl;
	    return -1;
	  }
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
