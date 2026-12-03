// workload.hpp - the 7 query families used by the benchmark.  Each reflects a
// concrete precision-medicine access pattern; together they cover single-attribute
// lookups, region queries and cross-attribute (multi-attribute) queries on
// both heavy (mega-gene) and tail genes.
#pragma once
#include <random>

#include "common.hpp"

namespace gv {

struct QuerySet {
  std::string id, desc;
  std::vector<Query> qs;
};

inline std::vector<QuerySet> make_workload(const Dataset& d, uint64_t seed = 7) {
  std::mt19937_64 rng(seed);
  const int G = d.n_genes();
  std::vector<int> order(G);
  for (int i = 0; i < G; ++i) order[i] = i;
  std::sort(order.begin(), order.end(), [&](int a, int b) { return d.gene_count[a] > d.gene_count[b]; });
  auto pick = [&](int lo, int hi) { return order[lo + rng() % (hi - lo)]; };  // rank range [lo,hi)
  int tail_lo = std::min(100, G / 2);

  std::vector<QuerySet> W;
  {
    QuerySet s{"A_heavy_gene", "all variants of one of the 5 most mutated genes (huge result)", {}};
    for (int i = 0; i < 50; ++i) { Query q; q.gene = pick(0, 5); s.qs.push_back(q); }
    W.push_back(std::move(s));
  }
  {
    QuerySet s{"B_tail_gene", "all variants of a rarely mutated gene (small result)", {}};
    for (int i = 0; i < 200; ++i) { Query q; q.gene = pick(tail_lo, G); s.qs.push_back(q); }
    W.push_back(std::move(s));
  }
  {
    QuerySet s{"C_heavy_region", "10% position window inside a top-5 gene", {}};
    for (int i = 0; i < 100; ++i) {
      Query q; q.gene = pick(0, 5);
      uint32_t lo = d.gene_pos_min[q.gene], hi = d.gene_pos_max[q.gene], span = hi - lo + 1, w = span / 10;
      q.pos_lo = lo + (uint32_t)(rng() % (span - w)); q.pos_hi = q.pos_lo + w;
      s.qs.push_back(q);
    }
    W.push_back(std::move(s));
  }
  {
    QuerySet s{"D_gene+multi_attr", "top-10 gene AND loss-of-function AND (likely)pathogenic AND AF<1%", {}};
    for (int i = 0; i < 100; ++i) {
      Query q; q.gene = pick(0, 10); q.cons_mask = CONS_LOF; q.cln_mask = CLN_PLP; q.afb_max = 1;
      s.qs.push_back(q);
    }
    W.push_back(std::move(s));
  }
  {
    QuerySet s{"E_cohort_multi_attr", "genome-wide: consequence AND significance AND AF<1% (no gene given)", {}};
    for (int i = 0; i < 30; ++i) {
      Query q; q.afb_max = 1;
      switch (i % 3) {
        case 0: q.cons_mask = CONS_LOF; q.cln_mask = CLN_PATH; break;
        case 1: q.cons_mask = CONS_MISSENSE; q.cln_mask = CLN_PATH; break;
        default: q.cons_mask = CONS_SPLICE; q.cln_mask = CLN_PLP; break;
      }
      s.qs.push_back(q);
    }
    W.push_back(std::move(s));
  }
  {
    QuerySet s{"F_patient", "all variants of one patient", {}};
    for (int i = 0; i < 200; ++i) { Query q; q.patient = (int64_t)(rng() % d.n_patients); s.qs.push_back(q); }
    W.push_back(std::move(s));
  }
  {
    QuerySet s{"G_gene+patient", "top-10 gene AND one patient (\"does patient X carry variants in gene Y?\")", {}};
    for (int i = 0; i < 200; ++i) {
      Query q; q.gene = pick(0, 10); q.patient = (int64_t)(rng() % d.n_patients); s.qs.push_back(q);
    }
    W.push_back(std::move(s));
  }
  return W;
}

}  // namespace gv
