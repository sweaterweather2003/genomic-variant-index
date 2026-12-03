// lsm.hpp - size-tiered LSM-tree (memtable + immutable sorted runs).
//   * writes go to an in-memory memtable (std::map), flushed as a sorted run
//   * when `fanout` runs accumulate at a level they are merged into one run at the next level
//   * every run keeps [min,max] fence keys and a Bloom filter over the *gene prefix*
//     of its keys, so point/range reads can skip runs that cannot contain the gene
//   * reads must probe the memtable + every surviving run  (read amplification)
#pragma once
#include <algorithm>
#include <cstdint>
#include <map>
#include <vector>

#include "common.hpp"

namespace gv {

class LSMTree {
 public:
  struct Run {
    std::vector<uint64_t> k;
    std::vector<uint32_t> v;
    uint64_t kmin = 0, kmax = 0;
    std::vector<uint64_t> bloom;  // bit array over gene ids
    bool maybe_gene(uint32_t gene) const {
      uint64_t m = bloom.size() * 64;
      for (int h = 0; h < 3; ++h) {
        uint64_t b = hash(gene, h) % m;
        if (!((bloom[b >> 6] >> (b & 63)) & 1)) return false;
      }
      return true;
    }
    static uint64_t hash(uint32_t g, int salt) {
      uint64_t x = (uint64_t)g * 0x9E3779B97F4A7C15ull + (uint64_t)salt * 0xBF58476D1CE4E5B9ull;
      x ^= x >> 30; x *= 0xBF58476D1CE4E5B9ull; x ^= x >> 27; x *= 0x94D049BB133111EBull; x ^= x >> 31;
      return x;
    }
  };

  explicit LSMTree(size_t memtable_cap = 32768, int fanout = 4) : cap_(memtable_cap), fanout_(fanout) {}

  void put(uint64_t key, uint32_t val) {
    mem_.emplace(key, val);
    if (mem_.size() >= cap_) flush();
  }
  void flush() {
    if (mem_.empty()) return;
    Run r;
    r.k.reserve(mem_.size()); r.v.reserve(mem_.size());
    for (auto& kv : mem_) { r.k.push_back(kv.first); r.v.push_back(kv.second); }
    mem_.clear();
    finalize(r);
    if (levels_.empty()) levels_.emplace_back();
    levels_[0].push_back(std::move(r));
    for (size_t L = 0; L < levels_.size(); ++L) {
      if ((int)levels_[L].size() < fanout_) break;
      Run m = merge(levels_[L]);
      levels_[L].clear();
      if (L + 1 == levels_.size()) levels_.emplace_back();
      levels_[L + 1].push_back(std::move(m));
    }
  }

  size_t n_runs() const { size_t n = 0; for (auto& l : levels_) n += l.size(); return n; }
  size_t bytes() const {
    size_t b = mem_.size() * 48;
    for (auto& l : levels_)
      for (auto& r : l) b += r.k.size() * 12 + r.bloom.size() * 8;
    return b;
  }

  // All entries with lo <= key <= hi.  If `gene` >= 0 the Bloom filter is consulted
  // first (the caller guarantees lo/hi lie inside that gene's key prefix).
  template <class F>
  void range(uint64_t lo, uint64_t hi, int gene, F&& f) const {
    for (auto it = mem_.lower_bound(lo); it != mem_.end() && it->first <= hi; ++it) f(it->first, it->second);
    for (auto& lvl : levels_)
      for (auto& r : lvl) {
        if (hi < r.kmin || lo > r.kmax) continue;
        if (gene >= 0 && !r.maybe_gene((uint32_t)gene)) continue;
        size_t i = std::lower_bound(r.k.begin(), r.k.end(), lo) - r.k.begin();
        for (; i < r.k.size() && r.k[i] <= hi; ++i) f(r.k[i], r.v[i]);
      }
  }

 private:
  size_t cap_;
  int fanout_;
  std::map<uint64_t, uint32_t> mem_;
  std::vector<std::vector<Run>> levels_;

  static void finalize(Run& r) {
    r.kmin = r.k.front(); r.kmax = r.k.back();
    std::vector<uint32_t> genes;
    for (uint64_t k : r.k) {
      uint32_t g = (uint32_t)(k >> (POS_BITS + ROW_BITS));
      if (genes.empty() || genes.back() != g) genes.push_back(g);
    }
    std::sort(genes.begin(), genes.end());
    genes.erase(std::unique(genes.begin(), genes.end()), genes.end());
    size_t bits = std::max<size_t>(64, genes.size() * 10);
    r.bloom.assign((bits + 63) / 64, 0);
    uint64_t m = r.bloom.size() * 64;
    for (uint32_t g : genes)
      for (int h = 0; h < 3; ++h) { uint64_t b = Run::hash(g, h) % m; r.bloom[b >> 6] |= 1ull << (b & 63); }
  }
  static Run merge(std::vector<Run>& runs) {
    std::vector<std::pair<uint64_t, uint32_t>> all;
    for (auto& r : runs)
      for (size_t i = 0; i < r.k.size(); ++i) all.push_back({r.k[i], r.v[i]});
    std::sort(all.begin(), all.end());
    Run m;
    m.k.reserve(all.size()); m.v.reserve(all.size());
    for (auto& kv : all) { m.k.push_back(kv.first); m.v.push_back(kv.second); }
    finalize(m);
    return m;
  }
};

}  // namespace gv
