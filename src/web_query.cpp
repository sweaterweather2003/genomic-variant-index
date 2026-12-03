#include <algorithm>
#include <array>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

#include "baselines.hpp"
#include "pindex.hpp"
#include "vcf_loader.hpp"

using namespace gv;

struct WebMethod {
  std::string id;
  Method* method;
  bool parallel;
};

struct DisplayData {
  std::vector<const Record*> first_rows;
  std::array<uint64_t, N_CONS> consequences{};
  std::array<uint64_t, N_CLN> significance{};
  std::unordered_map<uint32_t, uint64_t> patients;
};

static void write_error(const std::string& message) {
  std::cout << "ERROR\t" << message << '\n' << std::flush;
}

static void write_method_result(const WebMethod& method, double median_us,
                                const Result& result, const DisplayData& display) {
  std::cout << std::fixed << std::setprecision(3)
            << "METHOD\t" << method.id << '\t' << median_us << '\t'
            << result.count << '\t' << result.checksum << '\t';
  bool first = true;
  for (const Record* row : display.first_rows) {
    if (!first) std::cout << ';';
    first = false;
    std::cout << row->row << ':' << row->patient << ':' << row->gene << ':'
              << row->pos << ':' << (int)row->cons << ':' << (int)row->clnsig
              << ':' << (int)row->afb << ':' << std::setprecision(8) << row->af
              << std::setprecision(3);
  }
  std::cout << '\t';
  for (int i = 0; i < N_CONS; ++i) {
    if (i) std::cout << ',';
    std::cout << display.consequences[i];
  }
  std::cout << '\t';
  for (int i = 0; i < N_CLN; ++i) {
    if (i) std::cout << ',';
    std::cout << display.significance[i];
  }
  std::cout << '\t';
  first = true;
  for (const auto& entry : display.patients) {
    if (!first) std::cout << ',';
    first = false;
    std::cout << entry.first << ':' << entry.second;
  }
  std::cout << '\n' << std::flush;
}

int main(int argc, char** argv) {
  std::string vcf = "data/demo.vcf";
  int threads = (int)std::max(1u, std::thread::hardware_concurrency());
  int design_p = 0;
  int k = 4;
  size_t par_threshold = 0;
  bool serve = false;
  for (int i = 1; i < argc; ++i) {
    std::string arg = argv[i];
    if (arg == "--serve") {
      serve = true;
      continue;
    }
    if (i + 1 >= argc) {
      std::cerr << "missing value after " << arg << '\n';
      return 2;
    }
    std::string value = argv[++i];
    if (arg == "--vcf") vcf = value;
    else if (arg == "--threads") threads = atoi(value.c_str());
    else if (arg == "--design-p") design_p = atoi(value.c_str());
    else if (arg == "--k") k = atoi(value.c_str());
    else if (arg == "--par-threshold") par_threshold = (size_t)atoll(value.c_str());
    else {
      std::cerr << "unknown argument: " << arg << '\n';
      return 2;
    }
  }
  if (!serve) {
    std::cerr << "web_query requires --serve\n";
    return 2;
  }
  if (threads < 1 || k < 1) {
    std::cerr << "--threads and --k must be positive\n";
    return 2;
  }
  if (design_p <= 0) design_p = std::max(threads, 8);

  try {
    Dataset data = load_vcf(vcf);
    if (data.rows.empty()) throw std::runtime_error("dataset has no rows");
    const int genes = data.n_genes();
    ThreadPool pool(threads);
    FullScan scan(data.rows);
    CompositeBPT bpt(data.rows);
    ClusteredCompositeBPT clustered(data.rows);
    LSMComposite lsm(data.rows);
    MultiIndexBitmap bitmap(data.rows);
    PartitionedIndex hash(
        data.rows, genes, plan_hash(data.rows, genes, design_p),
        &pool, "Parallel hash-partition (skew-unaware)", par_threshold);
    PartitionedIndex proposed(
        data.rows, genes, plan_skew_aware(data.rows, genes, design_p, k),
        &pool, "PROPOSED: parallel skew-aware multi-attr", par_threshold);

    std::vector<WebMethod> methods = {
        {"full_scan", &scan, false},
        {"bptree", &bpt, false},
        {"clustered_bptree", &clustered, false},
        {"lsm", &lsm, false},
        {"bitmap", &bitmap, false},
        {"hash", &hash, true},
        {"proposed", &proposed, true},
    };

    std::cout << "READY\t" << data.rows.size() << '\t' << genes << '\t'
              << data.n_patients << '\n';
    for (int gene = 0; gene < genes; ++gene)
      std::cout << "GENE\t" << gene << '\t' << data.gene_names[gene]
                << '\t' << data.gene_count[gene] << '\t'
                << data.gene_pos_min[gene] << '\t'
                << data.gene_pos_max[gene] << '\n';
    for (uint32_t patient = 0; patient < data.patient_names.size(); ++patient)
      std::cout << "PATIENT\t" << patient << '\t' << data.patient_names[patient] << '\n';
    std::cout << std::flush;

    std::mt19937 rng(std::random_device{}());
    std::string line;
    while (std::getline(std::cin, line)) {
      try {
        std::istringstream input(line);
        Query query;
        int gene = -1;
        unsigned cons_mask = 0, cln_mask = 0;
        int afb_max = 0;
        int64_t patient = -1;
        if (!(input >> gene >> query.pos_lo >> query.pos_hi >> cons_mask
                    >> cln_mask >> afb_max >> patient)) {
          throw std::runtime_error("query must contain seven integer fields");
        }
        std::string extra;
        if (input >> extra) throw std::runtime_error("query contains extra fields");
        if (gene < -1 || gene >= genes) throw std::runtime_error("gene id is out of range");
        if (query.pos_lo > query.pos_hi || query.pos_hi > POS_MAX)
          throw std::runtime_error("position window is invalid");
        if (cons_mask > CONS_ALL || cons_mask == 0)
          throw std::runtime_error("consequence mask is invalid");
        if (cln_mask > CLN_ALL || cln_mask == 0)
          throw std::runtime_error("clinical-significance mask is invalid");
        if (afb_max < 0 || afb_max >= N_AFB)
          throw std::runtime_error("AF bucket is invalid");
        if (patient < -1 || patient >= data.n_patients)
          throw std::runtime_error("patient id is out of range");
        query.gene = gene;
        query.cons_mask = (uint8_t)cons_mask;
        query.cln_mask = (uint8_t)cln_mask;
        query.afb_max = (uint8_t)afb_max;
        query.patient = patient;

        const Result reference = scan_all(data.rows, query);
        std::vector<double> samples[7];
        Result results[7];
        std::vector<size_t> order(methods.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::shuffle(order.begin(), order.end(), rng);
        for (size_t i : order) results[i] = methods[i].method->query(query, methods[i].parallel);
        constexpr int repetitions = 5;
        for (int repetition = 0; repetition < repetitions; ++repetition) {
          std::shuffle(order.begin(), order.end(), rng);
          for (size_t i : order) {
            double start = now_us();
            results[i] = methods[i].method->query(query, methods[i].parallel);
            samples[i].push_back(now_us() - start);
          }
        }
        std::vector<double> medians(methods.size());
        for (size_t i = 0; i < methods.size(); ++i) {
          if (!(results[i] == reference))
            throw std::runtime_error("correctness check failed for " + methods[i].id);
          std::sort(samples[i].begin(), samples[i].end());
          medians[i] = samples[i][samples[i].size() / 2];
        }

        DisplayData display;
        for (const Record& row : data.rows) {
          if (!query.match(row)) continue;
          if (display.first_rows.size() < 50) display.first_rows.push_back(&row);
          ++display.consequences[row.cons];
          ++display.significance[row.clnsig];
          ++display.patients[row.patient];
        }
        std::vector<size_t> emit_order(methods.size());
        for (size_t i = 0; i < emit_order.size(); ++i) emit_order[i] = i;
        std::shuffle(emit_order.begin(), emit_order.end(), rng);
        for (size_t i : emit_order)
          write_method_result(methods[i], medians[i], results[i], display);
        std::cout << "DONE\n" << std::flush;
      } catch (const std::exception& error) {
        write_error(error.what());
      }
    }
  } catch (const std::exception& error) {
    std::cerr << "query worker failed: " << error.what() << '\n';
    return 1;
  }
  return 0;
}
