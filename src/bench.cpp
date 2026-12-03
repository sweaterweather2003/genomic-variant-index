// bench.cpp - comparison harness.
//   1. loads the VCF, builds every index (timed)
//   2. VERIFIES every method returns exactly the same rows as a full scan
//   3. measures per-query latency for 7 query families x all methods
//   4. measures multi-threaded throughput (inter-query parallelism)
//   5. skew sweep: how load balance degrades with Zipf skew, hash vs skew-aware partitioning
//   6. scaling model: ideal parallel latency from *measured* per-partition task costs
// All results are written as CSV into --out (default results/), analysed by scripts/analyze.py
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <random>
#include <thread>

#include "baselines.hpp"
#include "pindex.hpp"
#include "vcf_loader.hpp"
#include "workload.hpp"

using namespace gv;

struct Entry { Method* m; bool par; std::string label; };

struct Args {
  std::string vcf = "data/variants.vcf", out = "results";
  int threads = (int)std::max(1u, std::thread::hardware_concurrency());
  int design_p = 0;            // partitions are designed for this many workers (default max(threads,8))
  int k = 4;                   // over-decomposition factor of the skew-aware partitioner
  int reps = 3;
  uint64_t seed = 7;
  size_t par_threshold = 8192;
  size_t max_rows = (size_t)-1;
  bool verify_only = false;
};

static double pct(std::vector<double> v, double p) {
  std::sort(v.begin(), v.end());
  size_t i = (size_t)std::max(0.0, std::ceil(p * v.size()) - 1);
  return v[std::min(i, v.size() - 1)];
}

static double makespan(std::vector<double> c, int P) {
  std::sort(c.rbegin(), c.rend());
  std::vector<double> load(P, 0.0);
  for (double x : c) *std::min_element(load.begin(), load.end()) += x;
  return *std::max_element(load.begin(), load.end());
}

int main(int argc, char** argv) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  Args a;
  for (int i = 1; i < argc; ++i) {
    std::string s = argv[i];
    auto next = [&]() -> std::string { return i + 1 < argc ? argv[++i] : ""; };
    if (s == "--vcf") a.vcf = next();
    else if (s == "--out") a.out = next();
    else if (s == "--threads") a.threads = atoi(next().c_str());
    else if (s == "--design-p") a.design_p = atoi(next().c_str());
    else if (s == "--k") a.k = atoi(next().c_str());
    else if (s == "--reps") a.reps = atoi(next().c_str());
    else if (s == "--seed") a.seed = strtoull(next().c_str(), nullptr, 10);
    else if (s == "--par-threshold") a.par_threshold = (size_t)atoll(next().c_str());
    else if (s == "--max-rows") a.max_rows = (size_t)atoll(next().c_str());
    else if (s == "--verify-only") a.verify_only = true;
    else { fprintf(stderr, "unknown arg %s\n", s.c_str()); return 1; }
  }
  if (a.design_p <= 0) a.design_p = std::max(a.threads, 8);
  std::filesystem::create_directories(a.out);  // portable (no shell call)

  printf("== loading %s\n", a.vcf.c_str());
  double t0 = now_us();
  Dataset d = load_vcf(a.vcf, a.max_rows);
  const int G = d.n_genes();
  printf("   %zu rows, %d genes, %u patients, loaded in %.1f s\n", d.rows.size(), G, d.n_patients, (now_us() - t0) / 1e6);
  {
    std::vector<uint32_t> c(d.gene_count);
    std::sort(c.rbegin(), c.rend());
    double top1 = 100.0 * c[0] / d.rows.size(), top10 = 0;
    for (int i = 0; i < 10 && i < G; ++i) top10 += c[i];
    printf("   skew: top gene = %.1f%% of rows, top-10 genes = %.1f%%\n", top1, 100 * top10 / d.rows.size());
  }
  printf("   threads=%d  design_p=%d  hardware_concurrency=%u\n", a.threads, a.design_p, std::thread::hardware_concurrency());

  // ------------------------------------------------------------ build all indexes
  printf("== building indexes\n");
  ThreadPool pool(a.threads);
  FullScan scan(d.rows);
  CompositeBPT bpt(d.rows);
  ClusteredCompositeBPT clustered_bpt(d.rows);
  LSMComposite lsm(d.rows);
  MultiIndexBitmap mi(d.rows);

  double tp = now_us();
  PartitionPlan ph = plan_hash(d.rows, G, a.design_p);
  double plan_hash_ms = (now_us() - tp) / 1e3;
  PartitionedIndex hash_idx(d.rows, G, std::move(ph), &pool, "Parallel hash-partition (skew-unaware)", a.par_threshold);
  hash_idx.build_ms += plan_hash_ms;

  tp = now_us();
  PartitionPlan ps = plan_skew_aware(d.rows, G, a.design_p, a.k);
  double plan_skew_ms = (now_us() - tp) / 1e3;
  PartitionedIndex skew_idx(d.rows, G, std::move(ps), &pool, "PROPOSED: parallel skew-aware multi-attr", a.par_threshold);
  skew_idx.build_ms += plan_skew_ms;

  std::vector<Entry> E;
  scan.label = "Full scan";
  bpt.label = "B+Tree (gene,pos)";
  clustered_bpt.label = "Clustered B+Tree (gene,pos)";
  lsm.label = "LSM-Tree (gene,pos)";
  mi.label = "Multi-index + bitmap AND";
  E.push_back({&scan, false, scan.label});
  E.push_back({&bpt, false, bpt.label});
  E.push_back({&clustered_bpt, false, clustered_bpt.label});
  E.push_back({&lsm, false, lsm.label});
  E.push_back({&mi, false, mi.label});
  E.push_back({&hash_idx, true, hash_idx.label});
  E.push_back({&skew_idx, true, skew_idx.label});
  if (a.threads > 1) E.push_back({&skew_idx, false, "PROPOSED, 1 thread (ablation)"});

  {
    FILE* f = fopen((a.out + "/build.csv").c_str(), "w");
    fprintf(f, "method,build_ms,index_mb,clustered_data_copy_mb,detail\n");
    for (auto& e : E) {
      if (e.m == &skew_idx && !e.par) continue;
      double extra = e.m->clustered_data_bytes() / 1e6;
      std::string det = e.m == &lsm ? "runs=" + std::to_string(lsm.runs())
                        : e.m == &hash_idx ? "partitions=" + std::to_string(hash_idx.n_parts())
                        : e.m == &skew_idx ? "partitions=" + std::to_string(skew_idx.n_parts()) : "";
      printf("   %-44s build %9.1f ms  index %7.1f MB  %s\n", e.label.c_str(), e.m->build_ms, e.m->index_bytes() / 1e6, det.c_str());
      fprintf(f, "\"%s\",%.1f,%.2f,%.2f,%s\n", e.label.c_str(), e.m->build_ms, e.m->index_bytes() / 1e6, extra, det.c_str());
    }
    fclose(f);
  }

  // ------------------------------------------------------------ verify
  std::vector<QuerySet> W = make_workload(d, a.seed);
  printf("== verifying correctness (every method vs full scan)\n");
  size_t checked = 0, bad = 0;
  for (auto& qs : W)
    for (auto& q : qs.qs) {
      Result ref = scan_all(d.rows, q);
      for (auto& e : E) {
        Result r = e.m->query(q, e.par);
        if (!(r == ref)) { ++bad; if (bad < 10) printf("   MISMATCH %s on set %s: got %llu expected %llu\n", e.label.c_str(), qs.id.c_str(), (unsigned long long)r.count, (unsigned long long)ref.count); }
        ++checked;
      }
    }
  printf("   %zu (query,method) checks, %zu mismatches -> %s\n", checked, bad, bad ? "FAILED" : "ALL CORRECT");
  if (bad) return 2;
  if (a.verify_only) return 0;

  // ------------------------------------------------------------ latency
  printf("== latency (best of %d, microseconds per query)\n", a.reps);
  FILE* lf = fopen((a.out + "/latency.csv").c_str(), "w");
  fprintf(lf, "query_set,description,method,n_queries,avg_result_rows,mean_us,p50_us,p95_us\n");
  volatile uint64_t sink = 0;
  for (auto& qs : W) {
    double avg_rows = 0;
    for (auto& q : qs.qs) avg_rows += scan_all(d.rows, q).count;
    avg_rows /= qs.qs.size();
    printf("\n[%s] %s   (avg result = %.0f rows)\n", qs.id.c_str(), qs.desc.c_str(), avg_rows);
    double best_mean = 1e300; std::string best_name;
    std::vector<std::pair<std::string, double>> means;
    for (auto& e : E) {
      for (auto& q : qs.qs) sink += e.m->query(q, e.par).count;  // warm-up
      std::vector<double> t;
      for (auto& q : qs.qs) {
        double best = 1e300;
        for (int r = 0; r < a.reps; ++r) {
          double s = now_us();
          Result res = e.m->query(q, e.par);
          double dt = now_us() - s;
          sink += res.count;
          best = std::min(best, dt);
        }
        t.push_back(best);
      }
      double mean = 0; for (double x : t) mean += x; mean /= t.size();
      fprintf(lf, "%s,\"%s\",\"%s\",%zu,%.1f,%.2f,%.2f,%.2f\n", qs.id.c_str(), qs.desc.c_str(), e.label.c_str(), qs.qs.size(), avg_rows, mean, pct(t, .5), pct(t, .95));
      means.push_back({e.label, mean});
      if (mean < best_mean) { best_mean = mean; best_name = e.label; }
    }
    for (auto& m : means)
      printf("   %-44s %12.1f us %s\n", m.first.c_str(), m.second, m.first == best_name ? "  <== fastest" : "");
  }
  fclose(lf);

  // ------------------------------------------------------------ throughput
  printf("\n== throughput: mixed workload, %d client thread(s), inter-query parallelism\n", a.threads);
  {
    std::vector<Query> mix;
    for (auto& qs : W) for (auto& q : qs.qs) mix.push_back(q);
    std::mt19937_64 rng(1);
    std::shuffle(mix.begin(), mix.end(), rng);
    FILE* tf = fopen((a.out + "/throughput.csv").c_str(), "w");
    fprintf(tf, "method,threads,queries,seconds,qps\n");
    for (auto& e : E) {
      if (e.m == &skew_idx && !e.par) {  // ablation row == skew index run with allow_parallel=false anyway
        continue;
      }
      const int rounds = 2;
      std::atomic<size_t> next{0};
      std::atomic<uint64_t> acc{0};
      size_t total = mix.size() * rounds;
      double s = now_us();
      std::vector<std::thread> th;
      for (int t = 0; t < a.threads; ++t)
        th.emplace_back([&] {
          uint64_t local = 0;
          for (;;) {
            size_t i = next.fetch_add(1);
            if (i >= total) break;
            local += e.m->query(mix[i % mix.size()], false).count;  // each client runs its query inline
          }
          acc += local;
        });
      for (auto& t : th) t.join();
      double sec = (now_us() - s) / 1e6;
      printf("   %-44s %10.0f queries/s\n", e.label.c_str(), total / sec);
      fprintf(tf, "\"%s\",%d,%zu,%.4f,%.1f\n", e.label.c_str(), a.threads, total, sec, total / sec);
    }
    fclose(tf);
  }

  // ------------------------------------------------------------ skew sweep
  printf("\n== skew sweep: straggler factor (makespan / ideal) of partition loads, 1.00 = perfect\n");
  {
    FILE* sf = fopen((a.out + "/skew_sweep.csv").c_str(), "w");
    fprintf(sf, "zipf_s,top_gene_share,workers,scheme,straggler_factor\n");
    std::mt19937_64 rng(3);
    const size_t N = d.rows.size();
    const int SG = std::max(G, 2000);
    for (double s : {0.0, 0.5, 0.8, 1.0, 1.2, 1.5}) {
      std::vector<double> w(SG);
      double sum = 0;
      for (int i = 0; i < SG; ++i) sum += w[i] = std::pow(i + 1.0, -s);
      std::vector<Record> rows(N);
      std::discrete_distribution<int> dist(w.begin(), w.end());
      std::vector<size_t> cnt(SG, 0);
      for (size_t i = 0; i < N; ++i) {
        int g = dist(rng);
        cnt[g]++;
        rows[i] = Record{(uint32_t)i, (uint32_t)(rng() % (1u << 27)), 0, (uint16_t)g, 0, 0, 0, 0, 0.f};
      }
      double share = 100.0 * *std::max_element(cnt.begin(), cnt.end()) / N;
      for (int P : {8, 16, 32}) {
        auto h = plan_hash(rows, SG, P);
        auto k = plan_skew_aware(rows, SG, P, a.k);
        double fh = straggler_factor(h.part_rows, P), fk = straggler_factor(k.part_rows, P);
        fprintf(sf, "%.1f,%.2f,%d,hash(gene),%.3f\n", s, share, P, fh);
        fprintf(sf, "%.1f,%.2f,%d,skew-aware,%.3f\n", s, share, P, fk);
        if (P == 16) printf("   zipf s=%.1f (top gene %5.1f%%)  P=16: hash %.2fx   skew-aware %.2fx\n", s, share, fh, fk);
      }
    }
    fclose(sf);
  }

  // ------------------------------------------------------------ scaling model
  printf("\n== modelled parallel scaling (from measured single-thread per-partition task costs)\n");
  {
    FILE* mf = fopen((a.out + "/scaling_model.csv").c_str(), "w");
    fprintf(mf, "scheme,workers,query_set,avg_tasks,modelled_us\n");
    for (int P : {1, 2, 4, 8, 16, 32}) {
      PartitionPlan pa = plan_hash(d.rows, G, P), pb = plan_skew_aware(d.rows, G, P, a.k);
      PartitionedIndex ha(d.rows, G, std::move(pa), nullptr, "h", a.par_threshold);
      PartitionedIndex sb(d.rows, G, std::move(pb), nullptr, "s", a.par_threshold);
      struct Sch { const char* name; PartitionedIndex* idx; } schs[2] = {{"hash(gene)", &ha}, {"skew-aware", &sb}};
      for (auto& sc : schs)
        for (auto& qs : W) {
          if (qs.id[0] != 'A' && qs.id[0] != 'C' && qs.id[0] != 'D' && qs.id[0] != 'E') continue;
          double tot = 0, ntask = 0;
          for (auto& q : qs.qs) {
            std::vector<int> t = sc.idx->tasks(q);
            std::vector<double> cost;
            for (int p : t) {
              double best = 1e300;
              for (int r = 0; r < 3; ++r) {
                Result res; double s = now_us();
                sc.idx->run_task(p, q, res);
                best = std::min(best, now_us() - s);
                sink += res.count;
              }
              cost.push_back(best);
            }
            tot += makespan(cost, P);
            ntask += t.size();
          }
          double mean = tot / qs.qs.size();
          fprintf(mf, "%s,%d,%s,%.1f,%.2f\n", sc.name, P, qs.id.c_str(), ntask / qs.qs.size(), mean);
          if (qs.id[0] == 'A') printf("   P=%2d %-11s heavy-gene lookup: %9.1f us (avg %.1f tasks)\n", P, sc.name, mean, ntask / qs.qs.size());
        }
    }
    fclose(mf);
  }
  printf("\nDone. CSVs in %s/. Run: python3 scripts/analyze.py\n", a.out.c_str());
  return 0;
}
