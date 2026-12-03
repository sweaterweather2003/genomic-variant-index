// baselines.hpp - the "existing methods" the proposed index is compared against.
//
//   FullScan        no index; scan the heap                        (VCF/grep/bcftools-view style)
//   CompositeBPT    ONE non-clustered B+tree on (gene,pos)         (classic RDBMS composite index)
//   LSMComposite    LSM-tree on (gene,pos)                         (RocksDB/Bigtable style)
//   MultiIndexBitmap one B+tree per attribute + bitmap AND         (PostgreSQL BitmapAnd style)
//
// All of them store *row ids* pointing into the same patient-major heap, so a
// fetch costs a (mostly random) heap access.  Queries on attributes that the
// index does not cover (e.g. gene-less queries) fall back to a full scan,
// exactly like a real optimizer would.
#pragma once
#include "bptree.hpp"
#include "common.hpp"
#include "lsm.hpp"

namespace gv {

inline Result scan_all(const std::vector<Record>& heap, const Query& q) {
  Result r;
  for (const Record& x : heap)
    if (q.match(x)) r.add(x);
  return r;
}

// ------------------------------------------------------------------ FullScan
class FullScan : public Method {
 public:
  explicit FullScan(const std::vector<Record>& heap) : heap_(heap) { label = "Full scan"; }
  Result query(const Query& q, bool) override { return scan_all(heap_, q); }
  size_t index_bytes() const override { return 0; }
 private:
  const std::vector<Record>& heap_;
};

// ------------------------------------------------------------------ CompositeBPT
class CompositeBPT : public Method {
 public:
  explicit CompositeBPT(const std::vector<Record>& heap) : heap_(heap) {
    label = "B+Tree (gene,pos)";
    double t0 = now_us();
    for (const Record& r : heap) tree_.insert(ckey(r.gene, r.pos, r.row), r.row);  // online inserts
    build_ms = (now_us() - t0) / 1e3;
  }
  Result query(const Query& q, bool) override {
    if (q.gene < 0) return scan_all(heap_, q);  // index unusable
    Result res;
    tree_.range(ckey(q.gene, q.pos_lo, 0), ckey(q.gene, q.pos_hi, ROW_MASK),
                [&](uint64_t, uint32_t row) {
                  const Record& r = heap_[row];  // heap fetch
                  if (q.match(r)) res.add(r);
                });
    return res;
  }
  size_t index_bytes() const override { return tree_.bytes(); }
 private:
  const std::vector<Record>& heap_;
  BPlusTree tree_;
};

// ----------------------------------------------------- ClusteredCompositeBPT
class ClusteredCompositeBPT : public Method {
 public:
  explicit ClusteredCompositeBPT(const std::vector<Record>& heap) : rows_(heap) {
    label = "Clustered B+Tree (gene,pos)";
    double t0 = now_us();
    std::sort(rows_.begin(), rows_.end(), [](const Record& a, const Record& b) {
      if (a.gene != b.gene) return a.gene < b.gene;
      if (a.pos != b.pos) return a.pos < b.pos;
      return a.row < b.row;
    });
    for (uint32_t i = 0; i < rows_.size(); ++i)
      tree_.insert(ckey(rows_[i].gene, rows_[i].pos, i), i);
    build_ms = (now_us() - t0) / 1e3;
  }
  Result query(const Query& q, bool) override {
    if (q.gene < 0) return scan_all(rows_, q);
    Result res;
    tree_.range(ckey(q.gene, q.pos_lo, 0), ckey(q.gene, q.pos_hi, ROW_MASK),
                [&](uint64_t, uint32_t row) {
                  const Record& r = rows_[row];
                  if (q.match(r)) res.add(r);
                });
    return res;
  }
  size_t index_bytes() const override { return tree_.bytes(); }
  size_t clustered_data_bytes() const override { return rows_.size() * sizeof(Record); }
 private:
  std::vector<Record> rows_;
  BPlusTree tree_;
};

// ------------------------------------------------------------------ LSMComposite
class LSMComposite : public Method {
 public:
  explicit LSMComposite(const std::vector<Record>& heap) : heap_(heap), lsm_(32768, 4) {
    label = "LSM-Tree (gene,pos)";
    double t0 = now_us();
    for (const Record& r : heap) lsm_.put(ckey(r.gene, r.pos, r.row), r.row);  // streaming ingest
    build_ms = (now_us() - t0) / 1e3;
  }
  Result query(const Query& q, bool) override {
    if (q.gene < 0) return scan_all(heap_, q);
    Result res;
    lsm_.range(ckey(q.gene, q.pos_lo, 0), ckey(q.gene, q.pos_hi, ROW_MASK), q.gene,
               [&](uint64_t, uint32_t row) {
                 const Record& r = heap_[row];
                 if (q.match(r)) res.add(r);
               });
    return res;
  }
  size_t index_bytes() const override { return lsm_.bytes(); }
  size_t runs() const { return lsm_.n_runs(); }
 private:
  const std::vector<Record>& heap_;
  LSMTree lsm_;
};

// ------------------------------------------------------------------ MultiIndexBitmap
class MultiIndexBitmap : public Method {
 public:
  explicit MultiIndexBitmap(const std::vector<Record>& heap) : heap_(heap), W_((heap.size() + 63) / 64) {
    label = "Multi-index + bitmap AND";
    double t0 = now_us();
    for (const Record& r : heap) {
      gene_.insert(ckey(r.gene, r.pos, r.row), r.row);
      cons_.insert(akey(r.cons, r.row), r.row);
      cln_.insert(akey(r.clnsig, r.row), r.row);
      pat_.insert(akey(r.patient, r.row), r.row);
    }
    build_ms = (now_us() - t0) / 1e3;
  }
  Result query(const Query& q, bool) override {
    std::vector<uint64_t> bm, tmp;
    bool have = false;
    auto apply = [&](auto&& fill) {
      if (!have) { bm.assign(W_, 0); fill(bm); have = true; }
      else {
        tmp.assign(W_, 0); fill(tmp);
        for (size_t i = 0; i < W_; ++i) bm[i] &= tmp[i];
      }
    };
    auto set = [](std::vector<uint64_t>& b, uint32_t row) { b[row >> 6] |= 1ull << (row & 63); };
    if (q.gene >= 0)
      apply([&](auto& b) {
        gene_.range(ckey(q.gene, q.pos_lo, 0), ckey(q.gene, q.pos_hi, ROW_MASK),
                    [&](uint64_t, uint32_t row) { set(b, row); });
      });
    if (q.cons_mask != CONS_ALL)
      apply([&](auto& b) {
        for (int c = 0; c < N_CONS; ++c)
          if ((q.cons_mask >> c) & 1)
            cons_.range(akey(c, 0), akey(c, 0xFFFFFFFFu), [&](uint64_t, uint32_t row) { set(b, row); });
      });
    if (q.cln_mask != CLN_ALL)
      apply([&](auto& b) {
        for (int c = 0; c < N_CLN; ++c)
          if ((q.cln_mask >> c) & 1)
            cln_.range(akey(c, 0), akey(c, 0xFFFFFFFFu), [&](uint64_t, uint32_t row) { set(b, row); });
      });
    if (q.patient >= 0)
      apply([&](auto& b) {
        pat_.range(akey((uint32_t)q.patient, 0), akey((uint32_t)q.patient, 0xFFFFFFFFu),
                   [&](uint64_t, uint32_t row) { set(b, row); });
      });
    if (!have) return scan_all(heap_, q);
    Result res;
    for (size_t w = 0; w < W_; ++w) {
      uint64_t x = bm[w];
      while (x) {
        uint32_t row = (uint32_t)(w * 64 + __builtin_ctzll(x));
        x &= x - 1;
        const Record& r = heap_[row];  // heap fetch + recheck of remaining predicate (AF)
        if (q.match(r)) res.add(r);
      }
    }
    return res;
  }
  size_t index_bytes() const override { return gene_.bytes() + cons_.bytes() + cln_.bytes() + pat_.bytes(); }
 private:
  const std::vector<Record>& heap_;
  size_t W_;
  BPlusTree gene_, cons_, cln_, pat_;
};

}  // namespace gv
