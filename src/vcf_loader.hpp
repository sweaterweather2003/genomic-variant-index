// vcf_loader.hpp - parses a *flattened cohort VCF* (one line = patient x variant).
//
// Expected columns (tab separated):
//   CHROM POS ID REF ALT QUAL FILTER INFO SAMPLE
// INFO must carry GENE=<symbol>;CSQ=<consequence>;CLNSIG=<significance>;AF=<float>
// (what SnpEff / VEP + ClinVar/gnomAD annotation gives you; see README).
#pragma once
#include <cstdlib>
#include <stdexcept>
#include <unordered_map>

#include "common.hpp"

namespace gv {

inline int cons_id(const char* s, size_t n) {
  for (int i = 0; i < N_CONS - 1; ++i)
    if (strlen(CONS_NAMES[i]) == n && !strncmp(CONS_NAMES[i], s, n)) return i;
  return N_CONS - 1;  // "other"
}
inline int cln_id(const char* s, size_t n) {
  for (int i = 0; i < N_CLN; ++i) {
    if (strlen(CLN_NAMES[i]) == n && !strncmp(CLN_NAMES[i], s, n)) return i;
  }
  return 2;  // unknown -> Uncertain_significance
}
inline int chrom_id(const char* s) {
  if (!strncmp(s, "chr", 3)) s += 3;
  if (*s == 'X') return 23;
  if (*s == 'Y') return 24;
  if (*s == 'M') return 25;
  return atoi(s);
}

inline Dataset load_vcf(const std::string& path, size_t max_rows = (size_t)-1) {
  FILE* fp = fopen(path.c_str(), "r");
  if (!fp) throw std::runtime_error("cannot open " + path);
  static char buf[1 << 16];
  Dataset d;
  std::unordered_map<std::string, int> gmap, pmap;
  while (fgets(buf, sizeof buf, fp) && d.rows.size() < max_rows) {
    if (buf[0] == '#') continue;
    char* f[9];
    char* p = buf;
    int nf = 0;
    f[nf++] = p;
    for (; *p && nf < 9; ++p)
      if (*p == '\t') { *p = 0; f[nf++] = p + 1; }
    if (nf < 9) continue;
    size_t len = strlen(f[8]);
    while (len && (f[8][len - 1] == '\n' || f[8][len - 1] == '\r')) f[8][--len] = 0;

    Record r{};
    r.row = (uint32_t)d.rows.size();
    if (r.row > ROW_MASK) throw std::runtime_error("more than 4,194,303 rows: raise ROW_BITS");
    r.chrom = (uint8_t)chrom_id(f[0]);
    r.pos = (uint32_t)strtoul(f[1], nullptr, 10);
    if (r.pos > POS_MAX) throw std::runtime_error("position exceeds 2^28");
    // INFO
    std::string gene;
    r.cons = N_CONS - 1; r.clnsig = 2; r.af = 0.f;
    for (char* t = f[7]; t && *t;) {
      char* e = strchr(t, ';');
      size_t tl = e ? (size_t)(e - t) : strlen(t);
      if (!strncmp(t, "GENE=", 5)) gene.assign(t + 5, tl - 5);
      else if (!strncmp(t, "CSQ=", 4)) r.cons = (uint8_t)cons_id(t + 4, tl - 4);
      else if (!strncmp(t, "CLNSIG=", 7)) r.clnsig = (uint8_t)cln_id(t + 7, tl - 7);
      else if (!strncmp(t, "AF=", 3)) r.af = strtof(t + 3, nullptr);
      t = e ? e + 1 : nullptr;
    }
    r.afb = af_bucket(r.af);
    auto gi = gmap.emplace(gene, (int)gmap.size());
    if (gi.second) {
      d.gene_names.push_back(gene);
      d.gene_count.push_back(0);
      d.gene_pos_min.push_back(POS_MAX);
      d.gene_pos_max.push_back(0);
      if (gmap.size() >= (1u << 14)) throw std::runtime_error("more than 16383 genes");
    }
    r.gene = (uint16_t)gi.first->second;
    d.gene_count[r.gene]++;
    d.gene_pos_min[r.gene] = std::min(d.gene_pos_min[r.gene], r.pos);
    d.gene_pos_max[r.gene] = std::max(d.gene_pos_max[r.gene], r.pos);
    auto pi = pmap.emplace(f[8], (int)pmap.size());
    if (pi.second) d.patient_names.emplace_back(f[8]);
    r.patient = (uint32_t)pi.first->second;
    d.rows.push_back(r);
  }
  fclose(fp);
  d.n_patients = (uint32_t)pmap.size();
  return d;
}

}  // namespace gv
