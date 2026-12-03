// pindex.hpp - PARALLEL MULTI-ATTRIBUTE PARTITIONED VARIANT INDEX  (the proposed design)
//
//  Global level   : gene directory  gene -> [(partition, pos_min, pos_max, rows)]
//  Partition level: every partition is an independent, shared-nothing index unit
//      rows        clustered (sorted) by (gene, pos, row)  -> a gene region is a contiguous slice
//      B+tree      (gene,pos,local id) -> local id         -> locates the slice of any (gene, pos window)
//      postings    consequence[8] / clinical significance[5]: ascending local-id lists
//      patient     sorted (patient<<32 | local id) array
//  Query path:
//      1. route    directory lookup -> the partitions that can contain matches
//      2. plan     per partition: cost-based choice of the driving access path
//                  (B+tree slice  vs  consequence list  vs  significance list  vs  patient list),
//                  every list is first clipped to the gene slice
//      3. verify   the remaining predicates are checked on the contiguous clustered rows
//      4. execute  partitions run as dynamically scheduled tasks on a thread pool;
//                  cheap queries run inline (adaptive: avoids dispatch overhead)
//  Build is parallel too: each partition is sorted + indexed by a worker.
#pragma once
#include "bptree.hpp"
#include "common.hpp"
#include "partitioner.hpp"
#include "threadpool.hpp"

namespace gv {

struct Partition {
  std::vector<Record> rows;
  BPlusTree bt;
  std::vector<uint32_t> cons_l[N_CONS], cln_l[N_CLN];
  std::vector<uint64_t> pat;

  void build(std::vector<Record>&& in) {
    rows = std::move(in);
    std::sort(rows.begin(), rows.end(), [](const Record& a, const Record& b) {
      if (a.gene != b.gene) return a.gene < b.gene;
      if (a.pos != b.pos) return a.pos < b.pos;
      return a.row < b.row;
    });
    const uint32_t n = (uint32_t)rows.size();
    std::vector<uint64_t> keys(n);
    std::vector<uint32_t> vals(n);
    pat.reserve(n);
    for (uint32_t i = 0; i < n; ++i) {
      const Record& r = rows[i];
      keys[i] = ckey(r.gene, r.pos, i);
      vals[i] = i;
      cons_l[r.cons].push_back(i);
      cln_l[r.clnsig].push_back(i);
      pat.push_back(((uint64_t)r.patient << 32) | i);
    }
    bt.bulk_load(keys.data(), vals.data(), n);
    std::sort(pat.begin(), pat.end());
  }

  size_t index_bytes() const {
    size_t b = bt.bytes() + pat.size() * 8;
    for (auto& l : cons_l) b += l.size() * 4;
    for (auto& l : cln_l) b += l.size() * 4;
    return b;
  }

  using Rng = std::pair<const uint32_t*, const uint32_t*>;
  static Rng clip(const std::vector<uint32_t>& L, uint32_t a, uint32_t b) {
    auto lo = std::lower_bound(L.begin(), L.end(), a);
    auto hi = std::lower_bound(lo, L.end(), b);
    return {L.data() + (lo - L.begin()), L.data() + (hi - L.begin())};
  }

  // Executes the query on this partition (planning + execution).
  void execute(const Query& q, Result& out) const {
    const uint32_t n = (uint32_t)rows.size();
    uint32_t a = 0, b = n;
    if (q.gene >= 0) {  // B+tree locates the (gene, pos-window) slice
      a = bt.lower_bound_val(ckey(q.gene, q.pos_lo, 0), n);
      b = bt.lower_bound_val(ckey(q.gene, q.pos_hi, ROW_MASK) + 1, n);
    }
    if (a >= b) return;

    // ---- cost-based access-path selection ------------------------------------
    size_t best = b - a;
    int mode = 0;  // 0 = scan slice, 1 = consequence lists, 2 = significance lists, 3 = patient list
    Rng cr[N_CONS], sr[N_CLN], pr{nullptr, nullptr};
    int nc = 0, ns = 0;
    if (q.cons_mask != CONS_ALL) {
      size_t cost = 0;
      for (int c = 0; c < N_CONS; ++c)
        if ((q.cons_mask >> c) & 1) { cr[nc] = clip(cons_l[c], a, b); cost += cr[nc].second - cr[nc].first; ++nc; }
      if (cost < best) { best = cost; mode = 1; }
    }
    if (q.cln_mask != CLN_ALL) {
      size_t cost = 0;
      for (int c = 0; c < N_CLN; ++c)
        if ((q.cln_mask >> c) & 1) { sr[ns] = clip(cln_l[c], a, b); cost += sr[ns].second - sr[ns].first; ++ns; }
      if (cost < best) { best = cost; mode = 2; }
    }
    const uint64_t* plo = nullptr; const uint64_t* phi = nullptr;
    if (q.patient >= 0) {
      uint64_t base = (uint64_t)q.patient << 32;
      auto lo = std::lower_bound(pat.begin(), pat.end(), base | a);
      auto hi = std::lower_bound(lo, pat.end(), base | b);
      plo = pat.data() + (lo - pat.begin()); phi = pat.data() + (hi - pat.begin());
      if ((size_t)(phi - plo) < best) { best = phi - plo; mode = 3; }
    }

    // ---- execute driver, verify remaining predicates on clustered rows --------
    switch (mode) {
      case 0:
        for (uint32_t i = a; i < b; ++i) if (q.match(rows[i])) out.add(rows[i]);
        break;
      case 1:
        for (int t = 0; t < nc; ++t)
          for (const uint32_t* p = cr[t].first; p != cr[t].second; ++p) if (q.match(rows[*p])) out.add(rows[*p]);
        break;
      case 2:
        for (int t = 0; t < ns; ++t)
          for (const uint32_t* p = sr[t].first; p != sr[t].second; ++p) if (q.match(rows[*p])) out.add(rows[*p]);
        break;
      case 3:
        for (const uint64_t* p = plo; p != phi; ++p) {
          const Record& r = rows[(uint32_t)*p];
          if (q.match(r)) out.add(r);
        }
        break;
    }
  }
};

class PartitionedIndex : public Method {
 public:
  PartitionedIndex(const std::vector<Record>& heap, int n_genes, PartitionPlan plan, ThreadPool* pool,
                   std::string name, size_t par_threshold = 8192)
      : plan_(std::move(plan)), pool_(pool), thr_(par_threshold) {
    label = std::move(name);
    double t0 = now_us();
    const int P = plan_.nparts;
    std::vector<std::vector<Record>> bucket(P);
    for (int p = 0; p < P; ++p) bucket[p].reserve(plan_.part_rows[p]);
    for (const Record& r : heap) bucket[plan_.part_of_row[r.row]].push_back(r);
    parts_.resize(P);
    for (int p = 0; p < P; ++p) parts_[p] = std::make_unique<Partition>();
    auto build_one = [&](int p) { parts_[p]->build(std::move(bucket[p])); };
    if (pool_) pool_->parallel_for(P, build_one);                // parallel partition builds
    else for (int p = 0; p < P; ++p) build_one(p);
    n_ = heap.size();
    for (const Record& r : heap) {
      cons_cnt_[r.cons]++; cln_cnt_[r.clnsig]++;
      if (r.patient >= pat_cnt_.size()) pat_cnt_.resize(r.patient + 1, 0);
      pat_cnt_[r.patient]++;
    }
    build_ms = (now_us() - t0) / 1e3;
    (void)n_genes;
  }

  const PartitionPlan& plan() const { return plan_; }
  int n_parts() const { return (int)parts_.size(); }

  // partitions that may hold matches (deduplicated)
  std::vector<int> tasks(const Query& q) const {
    std::vector<int> t;
    if (q.gene >= 0) {
      if ((size_t)q.gene < plan_.dir.size())
        for (const Piece& p : plan_.dir[q.gene])
          if (p.pos_max >= q.pos_lo && p.pos_min <= q.pos_hi) t.push_back((int)p.part);
      std::sort(t.begin(), t.end());
      t.erase(std::unique(t.begin(), t.end()), t.end());
    } else {
      for (int p = 0; p < (int)parts_.size(); ++p)
        if (!parts_[p]->rows.empty()) t.push_back(p);
    }
    return t;
  }
  void run_task(int part, const Query& q, Result& r) const { parts_[part]->execute(q, r); }

  // cheap a-priori estimate of candidate rows -> decides inline vs parallel
  size_t estimate(const Query& q) const {
    double attr = (double)n_;
    if (q.cons_mask != CONS_ALL) { double s = 0; for (int c = 0; c < N_CONS; ++c) if ((q.cons_mask >> c) & 1) s += cons_cnt_[c]; attr = std::min(attr, s); }
    if (q.cln_mask != CLN_ALL) { double s = 0; for (int c = 0; c < N_CLN; ++c) if ((q.cln_mask >> c) & 1) s += cln_cnt_[c]; attr = std::min(attr, s); }
    if (q.patient >= 0 && (size_t)q.patient < pat_cnt_.size()) attr = std::min<double>(attr, pat_cnt_[q.patient]);
    if (q.gene < 0) return (size_t)attr;
    double slice = 0;
    for (const Piece& p : plan_.dir[q.gene]) {
      if (p.pos_max < q.pos_lo || p.pos_min > q.pos_hi) continue;
      double span = (double)p.pos_max - p.pos_min + 1;
      double ov = (double)std::min(p.pos_max, q.pos_hi) - std::max(p.pos_min, q.pos_lo) + 1;
      slice += p.nrows * std::max(0.0, ov) / span;
    }
    return (size_t)std::min(slice, attr * slice / std::max<double>(1, n_));
  }

  Result query(const Query& q, bool allow_parallel) override {
    std::vector<int> t = tasks(q);
    Result res;
    if (t.empty()) return res;
    if (!allow_parallel || !pool_ || pool_->threads() == 1 || t.size() == 1 || estimate(q) < thr_) {
      for (int p : t) parts_[p]->execute(q, res);
      return res;
    }
    std::sort(t.begin(), t.end(), [&](int a, int b) { return parts_[a]->rows.size() > parts_[b]->rows.size(); });
    struct alignas(64) Slot { Result r; };
    std::vector<Slot> slots(t.size());
    pool_->parallel_for((int)t.size(), [&](int i) { parts_[t[i]]->execute(q, slots[i].r); });
    for (auto& s : slots) res.merge(s.r);
    return res;
  }

  size_t index_bytes() const override {
    size_t b = 0;
    for (auto& p : parts_) b += p->index_bytes();
    return b;
  }
  size_t clustered_data_bytes() const override { return n_ * sizeof(Record); }

 private:
  PartitionPlan plan_;
  ThreadPool* pool_;
  size_t thr_, n_ = 0;
  std::vector<std::unique_ptr<Partition>> parts_;
  uint64_t cons_cnt_[N_CONS] = {0}, cln_cnt_[N_CLN] = {0};
  std::vector<uint32_t> pat_cnt_;
};

}  // namespace gv
