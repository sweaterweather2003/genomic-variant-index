// common.hpp - shared record layout, query model, composite-key packing.
#pragma once
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

namespace gv {

// ---------------------------------------------------------------- dictionaries
constexpr int N_CONS = 8, N_CLN = 5, N_AFB = 4;
inline const char* CONS_NAMES[N_CONS] = {
    "synonymous_variant", "missense_variant", "intron_variant",
    "splice_region_variant", "stop_gained", "frameshift_variant",
    "3_prime_UTR_variant", "other"};
inline const char* CLN_NAMES[N_CLN] = {"Benign", "Likely_benign",
                                       "Uncertain_significance",
                                       "Likely_pathogenic", "Pathogenic"};
// bit masks used by queries
constexpr uint8_t CONS_ALL = 0xFF, CLN_ALL = 0x1F;
constexpr uint8_t CONS_LOF = (1 << 4) | (1 << 5);      // stop_gained | frameshift
constexpr uint8_t CONS_MISSENSE = 1 << 1;
constexpr uint8_t CONS_SPLICE = 1 << 3;
constexpr uint8_t CLN_PATH = 1 << 4;                    // Pathogenic
constexpr uint8_t CLN_PLP = (1 << 3) | (1 << 4);        // Likely_pathogenic|Pathogenic
// allele-frequency buckets: 0:<0.001  1:<0.01  2:<0.05  3:>=0.05
inline uint8_t af_bucket(float af) {
  return af < 0.001f ? 0 : af < 0.01f ? 1 : af < 0.05f ? 2 : 3;
}

// ---------------------------------------------------------------- record
// One (patient, variant) observation.  `row` is the position in the original
// (patient-major) VCF order, i.e. the "heap" row id used by non-clustered indexes.
struct Record {
  uint32_t row;
  uint32_t pos;
  uint32_t patient;
  uint16_t gene;
  uint8_t chrom;
  uint8_t cons;    // consequence class 0..7
  uint8_t clnsig;  // 0..4
  uint8_t afb;     // AF bucket 0..3
  float af;
};

// ---------------------------------------------------------------- composite key
// 64-bit key:  gene(14) | pos(28) | rowid(22)  -> unique, sorts by (gene,pos,row)
constexpr int ROW_BITS = 22, POS_BITS = 28;
constexpr uint32_t ROW_MASK = (1u << ROW_BITS) - 1;
constexpr uint32_t POS_MAX = (1u << POS_BITS) - 1;
inline uint64_t ckey(uint32_t gene, uint32_t pos, uint32_t row) {
  return ((uint64_t)gene << (POS_BITS + ROW_BITS)) | ((uint64_t)pos << ROW_BITS) | row;
}
inline uint64_t akey(uint32_t attr, uint32_t row) { return ((uint64_t)attr << 32) | row; }

// ---------------------------------------------------------------- query
struct Query {
  int gene = -1;                       // -1 = any gene
  uint32_t pos_lo = 0, pos_hi = POS_MAX;
  uint8_t cons_mask = CONS_ALL;
  uint8_t cln_mask = CLN_ALL;
  uint8_t afb_max = N_AFB - 1;         // keep records with AF bucket <= afb_max
  int64_t patient = -1;                // -1 = any patient

  bool match(const Record& r) const {
    if (gene >= 0 && r.gene != gene) return false;
    if (r.pos < pos_lo || r.pos > pos_hi) return false;
    if (!((cons_mask >> r.cons) & 1)) return false;
    if (!((cln_mask >> r.clnsig) & 1)) return false;
    if (r.afb > afb_max) return false;
    if (patient >= 0 && (int64_t)r.patient != patient) return false;
    return true;
  }
};

// Order-independent result (count + checksum) -> used to verify every index
// returns *exactly* the same rows as a full scan.
struct Result {
  uint64_t count = 0, checksum = 0;
  void add(const Record& r) {
    ++count;
    checksum += (uint64_t)(r.row + 1) * 0x9E3779B97F4A7C15ull;
  }
  void merge(const Result& o) { count += o.count; checksum += o.checksum; }
  bool operator==(const Result& o) const { return count == o.count && checksum == o.checksum; }
};

// ---------------------------------------------------------------- timing
inline double now_us() {
  using namespace std::chrono;
  return duration<double, std::micro>(steady_clock::now().time_since_epoch()).count();
}

// ---------------------------------------------------------------- dataset
struct Dataset {
  std::vector<Record> rows;                 // heap, patient-major VCF order
  std::vector<std::string> gene_names;
  std::vector<uint32_t> gene_count;         // variants per gene
  std::vector<uint32_t> gene_pos_min, gene_pos_max;
  std::vector<std::string> patient_names;
  uint32_t n_patients = 0;
  int n_genes() const { return (int)gene_names.size(); }
};

// ---------------------------------------------------------------- method API
struct Method {
  std::string label;
  double build_ms = 0;
  virtual ~Method() = default;
  virtual Result query(const Query& q, bool allow_parallel) = 0;
  virtual size_t index_bytes() const = 0;   // index structures only (heap excluded)
  virtual size_t clustered_data_bytes() const { return 0; }
};

}  // namespace gv
