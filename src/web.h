#ifndef WEB_H
#define WEB_H

#include <chrono>
#include <boost/tokenizer.hpp>
#include <boost/asio.hpp>
#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/json_parser.hpp>

#include <nlohmann/json.hpp>

using boost::asio::ip::tcp;

namespace tracy {


  struct KnownVariation {
    typedef std::vector<std::string> TAlleles;
    int32_t pos;
    std::string id;
    std::string chr;
    TAlleles alleles;

    KnownVariation(int32_t const p, std::string const& name, std::string const& c, std::vector<std::string> const& a) : pos(p), id(name), chr(c), alleles(a) {}
  };

  std::string speciesArray[] = {"ciona_savignyi", "erinaceus_europaeus", "mastacembelus_armatus", "cavia_porcellus", "homo_sapiens", "pelodiscus_sinensis", "meleagris_gallopavo", "chlorocebus_sabaeus", "sphenodon_punctatus", "saimiri_boliviensis_boliviensis", "carlito_syrichta", "poecilia_mexicana", "chrysemys_picta_bellii", "poecilia_formosa", "mus_musculus_lpj", "cercocebus_atys", "tupaia_belangeri", "saccharomyces_cerevisiae", "oryzias_latipes", "tursiops_truncatus", "papio_anubis", "propithecus_coquereli", "myotis_lucifugus", "pan_paniscus", "mus_musculus_129s1svimj", "gorilla_gorilla", "amphilophus_citrinellus", "maylandia_zebra", "rhinopithecus_roxellana", "bos_taurus", "oryctolagus_cuniculus", "poecilia_reticulata", "otolemur_garnettii", "mus_musculus", "mus_musculus_casteij", "mesocricetus_auratus", "cebus_capucinus", "drosophila_melanogaster", "mola_mola", "sarcophilus_harrisii", "gasterosteus_aculeatus", "cricetulus_griseus_chok1gshd", "loxodonta_africana", "chinchilla_lanigera", "felis_catus", "mus_musculus_cbaj", "sorex_araneus", "taeniopygia_guttata", "heterocephalus_glaber_female", "mus_musculus_balbcj", "nomascus_leucogenys", "rhinopithecus_bieti", "mus_caroli", "mus_musculus_nodshiltj", "haplochromis_burtoni", "pongo_abelii", "heterocephalus_glaber_male", "danio_rerio", "caenorhabditis_elegans", "seriola_lalandi_dorsalis", "eptatretus_burgeri", "tetraodon_nigroviridis", "oryzias_melastigma", "fundulus_heteroclitus", "canis_lupus_dingo", "ficedula_albicollis", "xiphophorus_couchianus", "mustela_putorius_furo", "mus_musculus_dba2j", "acanthochromis_polyacanthus", "hippocampus_comes", "mus_spretus", "pygocentrus_nattereri", "amphiprion_ocellaris", "mus_musculus_akrj", "takifugu_rubripes", "procavia_capensis", "oreochromis_niloticus", "latimeria_chalumnae", "astyanax_mexicanus", "labrus_bergylta", "aotus_nancymaae", "seriola_dumerili", "stegastes_partitus", "ovis_aries", "cricetulus_griseus_crigri", "canis_familiaris", "mus_musculus_fvbnj", "gambusia_affinis", "amphiprion_percula", "periophthalmus_magnuspinnatus", "mus_musculus_aj", "vulpes_vulpes", "equus_asinus_asinus", "octodon_degus", "callithrix_jacchus", "mandrillus_leucophaeus", "ciona_intestinalis", "mus_pahari", "anabas_testudineus", "rattus_norvegicus", "notamacropus_eugenii", "monodelphis_domestica", "equus_caballus", "gopherus_agassizii", "panthera_pardus", "petromyzon_marinus", "scleropages_formosus", "microcebus_murinus", "pundamilia_nyererei", "anas_platyrhynchos", "astatotilapia_calliptera", "ictalurus_punctatus", "capra_hircus", "dipodomys_ordii", "ursus_maritimus", "macaca_mulatta", "pan_troglodytes", "poecilia_latipinna", "ursus_americanus", "macaca_fascicularis", "cyprinodon_variegatus", "peromyscus_maniculatus_bairdii", "choloepus_hoffmanni", "xiphophorus_maculatus", "nannospalax_galili", "panthera_tigris_altaica", "anolis_carolinensis", "mus_musculus_wsbeij", "microtus_ochrogaster", "jaculus_jaculus", "ornithorhynchus_anatinus", "phascolarctos_cinereus", "scophthalmus_maximus", "sus_scrofa", "mus_musculus_pwkphj", "ailuropoda_melanoleuca", "fukomys_damarensis", "esox_lucius", "xenopus_tropicalis", "cynoglossus_semilaevis", "dasypus_novemcinctus", "gallus_gallus", "oryzias_latipes_hni", "paramormyrops_kingsleyae", "vicugna_pacos", "mus_musculus_nzohlltj", "colobus_angolensis_palliatus", "monopterus_albus", "kryptolebias_marmoratus", "oryzias_latipes_hsok", "mus_musculus_c3hhej", "pteropus_vampyrus", "neolamprologus_brichardi", "cavia_aperea", "gadus_morhua", "lepisosteus_oculatus", "macaca_nemestrina", "echinops_telfairi", "ochotona_princeps", "ictidomys_tridecemlineatus", "mus_musculus_c57bl6nj"};


  inline bool
  speciesExist(std::string const& tiger) {
    //curl -o species -X GET --header 'Accept: application/json' http://rest.ensembl.org/info/species
    typedef std::set<std::string> TSpecies;
    TSpecies species(speciesArray, speciesArray + sizeof(speciesArray) / sizeof(speciesArray[0]));
    if (species.find(tiger) != species.end()) return true;
    else return false;
  }

  inline std::string
  fixSpeciesName(std::string const& sp) {
    if (speciesExist(sp)) return sp;
    else {
      std::string stem = boost::to_lower_copy(boost::filesystem::path(sp).stem().string());
      boost::char_separator<char> sep(".");
      typedef boost::tokenizer< boost::char_separator<char> > Tokenizer;
      Tokenizer tokens(stem, sep);
      Tokenizer::iterator tokIter = tokens.begin();
      if (tokIter!=tokens.end()) {
	std::string newsp=*tokIter++;
	if (tokIter!=tokens.end()) {
	  std::string version=*tokIter;
	  if ((newsp == "homo_sapiens") && (version == "grch37")) return "homo_sapiens_hg19";
	  if (speciesExist(newsp)) return newsp;
	}
      }
      return sp;
    }
  }

  // HTTP GET with a timeout
  inline int32_t
  _httpGet(std::string const& host, std::string const& path, std::string& body, int32_t const timeoutSec) {
    try {
      boost::asio::io_context io;
      tcp::resolver resolver(io);
      tcp::socket socket(io);
      boost::system::error_code ec;
      bool timedOut = false;
      auto runOp = [&]() {
	io.restart();
	io.run_for(std::chrono::seconds(timeoutSec));
	if (!io.stopped()) {
	  // Operation still pending, cancel it
	  timedOut = true;
	  boost::system::error_code ignored;
	  socket.close(ignored);
	  resolver.cancel();
	  io.run();
	}
      };

      // Connection
      tcp::resolver::results_type endpoints;
      resolver.async_resolve(host, "http", [&](boost::system::error_code const& e, tcp::resolver::results_type r) { ec = e; endpoints = r; });
      runOp();
      if ((timedOut) || (ec)) {
	std::cerr << "Cannot resolve " << host << (timedOut ? " (timeout)" : "") << std::endl;
	return 1;
      }
      boost::asio::async_connect(socket, endpoints, [&](boost::system::error_code const& e, tcp::endpoint const&) { ec = e; });
      runOp();
      if ((timedOut) || (ec)) {
	std::cerr << "Cannot connect to " << host << (timedOut ? " (timeout)" : "") << std::endl;
	return 1;
      }
      
      // Request
      std::string request = "GET " + path + " HTTP/1.0\r\nHost: " + host + "\r\nAccept: application/json\r\nConnection: close\r\n\r\n";
      boost::asio::async_write(socket, boost::asio::buffer(request), [&](boost::system::error_code const& e, std::size_t) { ec = e; });
      runOp();
      if ((timedOut) || (ec)) {
	std::cerr << "Request to " << host << " failed" << (timedOut ? " (timeout)" : "") << std::endl;
	return 1;
      }

      // Response until EOF
      std::string resp;
      std::vector<char> chunk(65536);
      std::chrono::steady_clock::time_point readStart = std::chrono::steady_clock::now();
      for(;;) {
	std::size_t received = 0;
	socket.async_read_some(boost::asio::buffer(chunk), [&](boost::system::error_code const& e, std::size_t n) { ec = e; received = n; });
	runOp();
	if (!timedOut) resp.append(chunk.data(), received);
	if ((!timedOut) && (ec == boost::asio::error::eof)) break;
	bool tooLong = (std::chrono::steady_clock::now() - readStart > std::chrono::seconds(300));
	if ((timedOut) || (ec) || (tooLong)) {
	  std::cerr << "Incomplete response from " << host << (((timedOut) || (tooLong)) ? " (timeout)" : "") << std::endl;
	  return 1;
	}
      }

      // Check response
      if (resp.substr(0, 5) != "HTTP/") {
	std::cerr << "Invalid response" << std::endl;
	return 1;
      }
      std::size_t sp = resp.find(' ');
      int32_t statusCode = 0;
      if (sp != std::string::npos) statusCode = std::atoi(resp.c_str() + sp + 1);
      if (statusCode != 200) {
	std::cerr << "Response returned with status code " << statusCode << std::endl;
	return 1;
      }
      std::size_t hdrEnd = resp.find("\r\n\r\n");
      if (hdrEnd == std::string::npos) {
	std::cerr << "Invalid response" << std::endl;
	return 1;
      }
      body = resp.substr(hdrEnd + 4);
    } catch (std::exception& e) {
      std::cerr << "Exception: " << e.what() << std::endl;
      return 1;
    }
    return 0;
  }

  // Ensembl sequence names lack the chr prefix
  inline std::string
  _ensemblChrName(std::string const& chr) {
    if ((chr == "chrM") || (chr == "chrMT")) return "MT";
    if ((chr.size() > 3) && (chr.substr(0, 3) == "chr")) return chr.substr(3);
    return chr;
  }

  // Check that the Ensembl assembly of the species matches the reference genome using the chromosome length
  template<typename TConfig>
  inline bool
  assemblyMatches(TConfig const& c, std::string const& chr, int64_t const chrLen) {
    std::string body;
    if (_httpGet(c.host, "/info/assembly/" + c.annotate + "/" + _ensemblChrName(chr) + "?content-type=application/json", body, 20)) return false;
    try {
      auto j = nlohmann::json::parse(body);
      int64_t ensLen = j.at("length");
      if (ensLen != chrLen) {
	std::cerr << "Warning: The reference genome differs from the current Ensembl assembly";
	if (j.find("assembly_name") != j.end()) std::cerr << " (" << j["assembly_name"].get<std::string>() << ")";
	std::cerr << ", " << chr << " has " << chrLen << "bp, Ensembl " << ensLen << "bp." << std::endl;
	return false;
      }
    } catch (std::exception& e) {
      std::cerr << "Warning: Ensembl assembly information cannot be parsed: " << e.what() << std::endl;
      return false;
    }
    return true;
  }

  template<typename TConfig>
  inline int32_t
  variantsInRegion(TConfig const& c, std::string const& locus, std::string& respstr) {
    return _httpGet(c.host, "/overlap/region/" + c.annotate + "/" + locus + "?feature=variation;content-type=application/json", respstr, 20);
  }

  inline void
  annotateVariants(std::vector<KnownVariation> const& kv, std::vector<Variant>& var) {
    for(uint32_t i = 0; i < var.size(); ++i) {
      for(uint32_t j = 0; j < kv.size(); ++j) {
	if (var[i].pos == kv[j].pos) {
	  if (_ensemblChrName(var[i].chr) == kv[j].chr) {
	    // Debug
	    //std::cout << var[i].ref << ',' << var[i].alt << std::endl;
	    //for(uint32_t k = 0; k < kv[j].alleles.size(); ++k) {
	    //std::cout << kv[j].alleles[k] << ',';
	    //}
	    //std::cout << std::endl;
	    // Match alleles
	    if (var[i].ref == kv[j].alleles[0]) {
	      for(uint32_t k = 1; k < kv[j].alleles.size(); ++k) {
		if (var[i].alt == kv[j].alleles[k]) {
		  var[i].id = kv[j].id;
		  break;
		}
	      }
	    }	  
	  }
	}
      }
    }
  }

  inline int32_t
  parseKnownVariants(std::string const& jsonString, std::vector<KnownVariation>& kv) {
    try {
      auto j = nlohmann::json::parse(jsonString);
      //std::cout << std::setw(4) << j << std::endl;

      // Collect annotated variants
      for(auto it = j.begin(); it != j.end(); ++it) {
	//std::cout << std::setw(4) << *it << std::endl;
	auto var = *it;
	if (var["alleles"].size() > 1) {
	  int32_t strand = var["strand"];
	  // Fwd strand
	  if (strand == 1) {
	    int32_t start = var["start"];
	    int32_t end = var["end"];
	    // Only SNPs
	    if (start == end) {
	      std::string chr = var["seq_region_name"];
	      std::string id = var["id"];
	      std::vector<std::string> alleles;
	      for(uint32_t i = 0; i <  var["alleles"].size(); ++i) {
		if (var["alleles"][i] != "-") {
		  std::string al = var["alleles"][i];
		  if (al.size() == 1) alleles.push_back(al);
		}
	      }
	      if (alleles.size() > 1) kv.push_back(KnownVariation(start, id, chr, alleles));
	    }
	  }
	}
      }
    } catch (std::exception& e) {
      std::cerr << "Warning: Variant annotation response cannot be parsed: " << e.what() << std::endl;
      kv.clear();
      return 0;
    }
    return kv.size();
  }
    

}

#endif
