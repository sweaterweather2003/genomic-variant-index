#include <algorithm>
#include <array>
#include <atomic>
#include <cstdio>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../src/baselines.hpp"
#include "../src/partitioner.hpp"
#include "../src/pindex.hpp"

using namespace gv;

static void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

static void test_insert_matches_bulk_load() {
  std::vector<std::pair<uint64_t, uint32_t>> entries;
  for (uint32_t row = 0; row < 10000; ++row) {
    uint32_t gene = row % 31;
    uint32_t pos = (row * 7919u) % (1u << 20);
    entries.push_back({ckey(gene, pos, row), row});
  }
  std::sort(entries.begin(), entries.end());
  std::vector<uint64_t> keys(entries.size());
  std::vector<uint32_t> values(entries.size());
  for (size_t i = 0; i < entries.size(); ++i) {
    keys[i] = entries[i].first;
    values[i] = entries[i].second;
  }
  BPlusTree inserted, bulk;
  std::mt19937 rng(31);
  std::shuffle(entries.begin(), entries.end(), rng);
  for (const auto& entry : entries) inserted.insert(entry.first, entry.second);
  bulk.bulk_load(keys.data(), values.data(), keys.size());
  require(inserted.size() == bulk.size(), "insert and bulk-load sizes differ");

  for (int test = 0; test < 25; ++test) {
    uint64_t lo = keys[(size_t)test * (keys.size() - 1) / 25];
    uint64_t hi = keys[(size_t)(test + 1) * (keys.size() - 1) / 25];
    std::vector<std::pair<uint64_t, uint32_t>> a, b;
    inserted.range(lo, hi, [&](uint64_t key, uint32_t value) { a.push_back({key, value}); });
    bulk.range(lo, hi, [&](uint64_t key, uint32_t value) { b.push_back({key, value}); });
    require(a == b, "insert and bulk-load range results differ");
  }
}

static std::vector<Record> make_rows() {
  std::vector<Record> rows;
  rows.reserve(4096);
  for (uint32_t row = 0; row < 4096; ++row) {
    uint16_t gene = row < 2000 ? 0 : row < 3200 ? 1 : (uint16_t)(2 + row % 38);
    uint32_t pos = (row * 97u) % 50000u + 1;
    rows.push_back(Record{row, pos, row % 23, gene, 22,
                          (uint8_t)(row % N_CONS), (uint8_t)(row % N_CLN),
                          (uint8_t)(row % N_AFB), 0.001f * (row % 100)});
  }
  return rows;
}

static void test_partition_load_bound() {
  auto rows = make_rows();
  const int workers = 8, k = 4;
  PartitionPlan plan = plan_skew_aware(rows, 40, workers, k);
  const uint64_t bound = 2 * ((rows.size() + plan.nparts - 1) / plan.nparts);
  const uint64_t maximum = *std::max_element(plan.part_rows.begin(), plan.part_rows.end());
  require(maximum <= bound, "skew-aware partition exceeded 2N/(P*k) bound");
}

static void test_directory_routing() {
  auto rows = make_rows();
  PartitionPlan plan = plan_skew_aware(rows, 40, 4, 3);
  ThreadPool pool(2);
  PartitionedIndex index(rows, 40, std::move(plan), &pool, "test", 0);
  Query query;
  query.gene = 0;
  query.pos_lo = 10000;
  query.pos_hi = 30000;
  std::vector<int> tasks = index.tasks(query);
  std::set<int> routed(tasks.begin(), tasks.end());
  require(!routed.empty(), "directory did not route an overlapping gene range");
  for (const Record& row : rows) {
    if (row.gene == query.gene && row.pos >= query.pos_lo && row.pos <= query.pos_hi)
      require(routed.count((int)index.plan().part_of_row[row.row]) != 0,
              "directory omitted a partition containing a matching row");
  }
  require(index.query(query, true) == scan_all(rows, query),
          "directory-routed query differs from full scan");
  query.gene = 40;
  require(index.tasks(query).empty(), "directory routed a gene with no rows");
}

static void test_threadpool_parallel_for_completion() {
  ThreadPool pool(2);
  for (int iteration = 0; iteration < 1000; ++iteration) {
    std::array<std::atomic<int>, 8> counts;
    for (auto& count : counts) count.store(0);
    pool.parallel_for((int)counts.size(), [&](int i) {
      counts[(size_t)i].fetch_add(1);
    });
    for (const auto& count : counts)
      require(count.load() == 1, "parallel_for did not complete each task exactly once");
  }
}

int main() {
  try {
    test_insert_matches_bulk_load();
    test_partition_load_bound();
    test_directory_routing();
    test_threadpool_parallel_for_completion();
    std::puts("C++ index tests passed");
    return 0;
  } catch (const std::exception& error) {
    std::fprintf(stderr, "test failure: %s\n", error.what());
    return 1;
  }
}
