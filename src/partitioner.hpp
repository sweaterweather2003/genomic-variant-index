// partitioner.hpp - decides which partition every variant row lives in.
//
//  plan_hash        classic "hash(gene) % P" (skew-UNAWARE): all rows of a gene land on
//                   one partition, so a mega-gene (TTN-like) makes one worker the straggler.
//
//  plan_skew_aware  PROPOSED.  P*k partitions (k = over-decomposition factor):
//                   1. count variants per gene
//                   2. target = N / (P*k)
//                   3. genes with more rows than `target` are cut into equal-depth
//                      *position ranges* (chunks of <= target rows)  -> heavy genes are
//                      spread over many partitions and can be searched in parallel
//                   4. every chunk / light gene is a "unit"; units are packed onto the
//                      partitions with LPT (largest-unit-first, least-loaded-bin) greedy
//                   5. a gene directory records (partition, pos_min, pos_max) pieces so
//                      region queries only touch the pieces that overlap the window
#pragma once
#include <algorithm>
#include <queue>
#include <string>
#include <vector>

#include "common.hpp"

namespace gv {

struct Piece {
  uint32_t part, pos_min, pos_max, nrows;
};

struct PartitionPlan {
  std::string scheme;
  int nparts = 0;
  std::vector<uint32_t> part_of_row;            // row id -> partition
  std::vector<std::vector<Piece>> dir;          // gene   -> pieces
  std::vector<uint64_t> part_rows;              // partition -> #rows
};

inline PartitionPlan plan_hash(const std::vector<Record>& rows, int ngenes, int P) {
  PartitionPlan pl;
  pl.scheme = "hash(gene)";
  pl.nparts = std::max(1, P);
  pl.part_of_row.resize(rows.size());
  pl.dir.assign(ngenes, {});
  pl.part_rows.assign(pl.nparts, 0);
  std::vector<Piece> acc(ngenes, Piece{0, POS_MAX, 0, 0});
  for (const Record& r : rows) {
    uint32_t p = (uint32_t)(((uint64_t)r.gene * 0x9E3779B97F4A7C15ull >> 33) % pl.nparts);
    pl.part_of_row[r.row] = p;
    pl.part_rows[p]++;
    Piece& a = acc[r.gene];
    a.part = p; a.nrows++;
    a.pos_min = std::min(a.pos_min, r.pos); a.pos_max = std::max(a.pos_max, r.pos);
  }
  for (int g = 0; g < ngenes; ++g)
    if (acc[g].nrows) pl.dir[g].push_back(acc[g]);
  return pl;
}

inline PartitionPlan plan_skew_aware(const std::vector<Record>& rows, int ngenes, int P, int k = 4) {
  PartitionPlan pl;
  pl.scheme = "skew-aware";
  pl.nparts = std::max(1, P) * std::max(1, k);
  const size_t N = rows.size();
  pl.part_of_row.assign(N, 0);
  pl.dir.assign(ngenes, {});
  pl.part_rows.assign(pl.nparts, 0);
  const size_t target = std::max<size_t>(1, (N + pl.nparts - 1) / pl.nparts);

  std::vector<std::vector<uint32_t>> by_gene(ngenes);
  for (const Record& r : rows) by_gene[r.gene].push_back(r.row);

  struct Unit { int gene; size_t b, e; uint32_t pmin, pmax; size_t size() const { return e - b; } };
  std::vector<Unit> units;
  for (int g = 0; g < ngenes; ++g) {
    auto& v = by_gene[g];
    if (v.empty()) continue;
    if (v.size() > target) {  // heavy gene -> equal-depth position chunks
      std::sort(v.begin(), v.end(), [&](uint32_t a, uint32_t b) {
        return rows[a].pos != rows[b].pos ? rows[a].pos < rows[b].pos : a < b;
      });
      size_t m = (v.size() + target - 1) / target;
      for (size_t c = 0; c < m; ++c) {
        size_t b = v.size() * c / m, e = v.size() * (c + 1) / m;
        units.push_back({g, b, e, rows[v[b]].pos, rows[v[e - 1]].pos});
      }
    } else {
      uint32_t lo = POS_MAX, hi = 0;
      for (uint32_t id : v) { lo = std::min(lo, rows[id].pos); hi = std::max(hi, rows[id].pos); }
      units.push_back({g, 0, v.size(), lo, hi});
    }
  }
  std::sort(units.begin(), units.end(), [](const Unit& a, const Unit& b) { return a.size() > b.size(); });
  using LP = std::pair<uint64_t, int>;
  std::priority_queue<LP, std::vector<LP>, std::greater<LP>> heap;
  for (int p = 0; p < pl.nparts; ++p) heap.push({0, p});
  for (const Unit& u : units) {
    auto [load, p] = heap.top(); heap.pop();
    heap.push({load + u.size(), p});
    auto& v = by_gene[u.gene];
    for (size_t i = u.b; i < u.e; ++i) pl.part_of_row[v[i]] = p;
    pl.part_rows[p] += u.size();
    pl.dir[u.gene].push_back({(uint32_t)p, u.pmin, u.pmax, (uint32_t)u.size()});
  }
  return pl;
}

// straggler factor = makespan / ideal, when scheduling partition sizes on P workers (LPT).
// 1.0 = perfect balance.  Used for build-style / scan-all work proportional to rows.
inline double straggler_factor(const std::vector<uint64_t>& part_rows, int P) {
  std::vector<uint64_t> s(part_rows);
  std::sort(s.rbegin(), s.rend());
  std::vector<uint64_t> load(P, 0);
  uint64_t total = 0;
  for (uint64_t x : s) {
    *std::min_element(load.begin(), load.end()) += x;
    total += x;
  }
  uint64_t mk = *std::max_element(load.begin(), load.end());
  return total ? (double)mk / ((double)total / P) : 1.0;
}

}  // namespace gv
