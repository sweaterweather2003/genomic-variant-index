// bptree.hpp - in-memory B+ tree, uint64 key -> uint32 value (unique keys).
//   * insert()     : classic online insertion with node splits (used by baselines)
//   * bulk_load()  : bottom-up load from sorted input (used by partitions)
//   * lower_bound / range() : ordered scans through the linked leaf level
// Read-only operations are thread-safe once building has finished.
#pragma once
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <vector>

namespace gv {

class BPlusTree {
 public:
  static constexpr int CAP = 64;  // max keys per node
  struct Leaf {
    uint16_t n = 0;
    uint64_t k[CAP];
    uint32_t v[CAP];
    Leaf* next = nullptr;
  };
  struct Inner {
    uint16_t n = 0;
    uint64_t k[CAP];
    void* c[CAP + 1];
  };
  struct Cursor {
    const Leaf* l = nullptr;
    int i = 0;
    bool valid() const { return l != nullptr; }
    uint64_t key() const { return l->k[i]; }
    uint32_t val() const { return l->v[i]; }
    void next() {
      if (++i >= l->n) { l = l->next; i = 0; }
    }
  };

  BPlusTree() = default;
  BPlusTree(const BPlusTree&) = delete;
  BPlusTree& operator=(const BPlusTree&) = delete;
  ~BPlusTree() { clear(); }

  void clear() {
    for (auto* l : leaves_) delete l;
    for (auto* n : inners_) delete n;
    leaves_.clear(); inners_.clear();
    root_ = nullptr; height_ = 0; size_ = 0;
  }
  size_t size() const { return size_; }
  int height() const { return height_ + 1; }
  size_t bytes() const { return leaves_.size() * sizeof(Leaf) + inners_.size() * sizeof(Inner); }

  // ------------------------------------------------------------- insert
  void insert(uint64_t key, uint32_t val) {
    if (!root_) {
      Leaf* l = new_leaf();
      l->k[0] = key; l->v[0] = val; l->n = 1;
      root_ = l; height_ = 0; size_ = 1;
      return;
    }
    Split s = ins(root_, height_, key, val);
    if (s.did) {
      Inner* r = new_inner();
      r->n = 1; r->k[0] = s.key; r->c[0] = root_; r->c[1] = s.right;
      root_ = r; ++height_;
    }
    ++size_;
  }

  // ------------------------------------------------------------- bulk load
  // keys must be strictly ascending.
  void bulk_load(const uint64_t* keys, const uint32_t* vals, size_t n) {
    clear();
    if (!n) return;
    std::vector<std::pair<uint64_t, void*>> level;
    Leaf* prev = nullptr;
    for (size_t i = 0; i < n; i += CAP) {
      Leaf* l = new_leaf();
      size_t m = std::min<size_t>(CAP, n - i);
      memcpy(l->k, keys + i, m * 8);
      memcpy(l->v, vals + i, m * 4);
      l->n = (uint16_t)m;
      if (prev) prev->next = l;
      prev = l;
      level.push_back({l->k[0], l});
    }
    size_ = n; height_ = 0;
    while (level.size() > 1) {
      std::vector<std::pair<uint64_t, void*>> up;
      for (size_t i = 0; i < level.size(); i += CAP + 1) {
        size_t m = std::min<size_t>(CAP + 1, level.size() - i);
        Inner* in = new_inner();
        in->n = (uint16_t)(m - 1);
        for (size_t j = 0; j < m; ++j) in->c[j] = level[i + j].second;
        for (size_t j = 1; j < m; ++j) in->k[j - 1] = level[i + j].first;
        up.push_back({level[i].first, in});
      }
      level.swap(up);
      ++height_;
    }
    root_ = level[0].second;
  }

  // ------------------------------------------------------------- search
  Cursor lower_bound(uint64_t key) const {
    const Leaf* l = find_leaf(key);
    if (!l) return {};
    int i = (int)(std::lower_bound(l->k, l->k + l->n, key) - l->k);
    if (i >= l->n) { l = l->next; i = 0; }
    return Cursor{l, i};
  }
  // value of the first entry with key >= `key`, or `dflt` if none
  uint32_t lower_bound_val(uint64_t key, uint32_t dflt) const {
    Cursor c = lower_bound(key);
    return c.valid() ? c.val() : dflt;
  }
  // visit all (key,val) with lo <= key <= hi in ascending order
  template <class F>
  void range(uint64_t lo, uint64_t hi, F&& f) const {
    for (Cursor c = lower_bound(lo); c.valid() && c.key() <= hi; c.next()) f(c.key(), c.val());
  }

 private:
  struct Split { bool did = false; uint64_t key = 0; void* right = nullptr; };
  void* root_ = nullptr;
  int height_ = 0;  // 0 => root is a leaf
  size_t size_ = 0;
  std::vector<Leaf*> leaves_;
  std::vector<Inner*> inners_;

  Leaf* new_leaf() { leaves_.push_back(new Leaf()); return leaves_.back(); }
  Inner* new_inner() { inners_.push_back(new Inner()); return inners_.back(); }

  const Leaf* find_leaf(uint64_t key) const {
    if (!root_) return nullptr;
    const void* p = root_;
    for (int h = height_; h > 0; --h) {
      const Inner* in = (const Inner*)p;
      p = in->c[std::upper_bound(in->k, in->k + in->n, key) - in->k];
    }
    return (const Leaf*)p;
  }

  Split ins(void* node, int h, uint64_t key, uint32_t val) {
    if (h == 0) {
      Leaf* l = (Leaf*)node;
      int pos = (int)(std::upper_bound(l->k, l->k + l->n, key) - l->k);
      if (l->n < CAP) {
        memmove(l->k + pos + 1, l->k + pos, (l->n - pos) * 8);
        memmove(l->v + pos + 1, l->v + pos, (l->n - pos) * 4);
        l->k[pos] = key; l->v[pos] = val; l->n++;
        return {};
      }
      uint64_t tk[CAP + 1]; uint32_t tv[CAP + 1];
      memcpy(tk, l->k, pos * 8);            memcpy(tv, l->v, pos * 4);
      tk[pos] = key;                         tv[pos] = val;
      memcpy(tk + pos + 1, l->k + pos, (CAP - pos) * 8);
      memcpy(tv + pos + 1, l->v + pos, (CAP - pos) * 4);
      int total = CAP + 1, left = (total + 1) / 2;
      Leaf* r = new_leaf();
      l->n = (uint16_t)left;
      memcpy(l->k, tk, left * 8);            memcpy(l->v, tv, left * 4);
      r->n = (uint16_t)(total - left);
      memcpy(r->k, tk + left, (total - left) * 8);
      memcpy(r->v, tv + left, (total - left) * 4);
      r->next = l->next; l->next = r;
      return {true, r->k[0], r};
    }
    Inner* in = (Inner*)node;
    int i = (int)(std::upper_bound(in->k, in->k + in->n, key) - in->k);
    Split s = ins(in->c[i], h - 1, key, val);
    if (!s.did) return {};
    if (in->n < CAP) {
      memmove(in->k + i + 1, in->k + i, (in->n - i) * 8);
      memmove(in->c + i + 2, in->c + i + 1, (in->n - i) * sizeof(void*));
      in->k[i] = s.key; in->c[i + 1] = s.right; in->n++;
      return {};
    }
    uint64_t tk[CAP + 1]; void* tc[CAP + 2];
    memcpy(tk, in->k, i * 8);               memcpy(tc, in->c, (i + 1) * sizeof(void*));
    tk[i] = s.key;                           tc[i + 1] = s.right;
    memcpy(tk + i + 1, in->k + i, (CAP - i) * 8);
    memcpy(tc + i + 2, in->c + i + 1, (CAP - i) * sizeof(void*));
    int total = CAP + 1, mid = total / 2;
    Inner* r = new_inner();
    in->n = (uint16_t)mid;
    memcpy(in->k, tk, mid * 8);             memcpy(in->c, tc, (mid + 1) * sizeof(void*));
    r->n = (uint16_t)(total - mid - 1);
    memcpy(r->k, tk + mid + 1, r->n * 8);   memcpy(r->c, tc + mid + 1, (r->n + 1) * sizeof(void*));
    return {true, tk[mid], r};
  }
};

}  // namespace gv
