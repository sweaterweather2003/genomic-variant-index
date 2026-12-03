#include <cstdlib>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>

#if defined(_WIN32)
#define NOMINMAX
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#endif

#include "baselines.hpp"
#include "pindex.hpp"
#include "vcf_loader.hpp"

using namespace gv;

static uint64_t peak_rss_bytes() {
#if defined(_WIN32)
  HMODULE psapi = LoadLibraryW(L"psapi.dll");
  if (!psapi) throw std::runtime_error("cannot load psapi.dll for peak working-set measurement");
  using GetProcessMemoryInfoFn =
      BOOL(WINAPI*)(HANDLE, PPROCESS_MEMORY_COUNTERS, DWORD);
  auto get_info = reinterpret_cast<GetProcessMemoryInfoFn>(
      GetProcAddress(psapi, "GetProcessMemoryInfo"));
  PROCESS_MEMORY_COUNTERS counters{};
  counters.cb = sizeof(counters);
  BOOL ok = get_info && get_info(GetCurrentProcess(), &counters, sizeof(counters));
  FreeLibrary(psapi);
  if (!ok) throw std::runtime_error("GetProcessMemoryInfo failed");
  return static_cast<uint64_t>(counters.PeakWorkingSetSize);
#else
  rusage usage{};
  if (getrusage(RUSAGE_SELF, &usage) != 0)
    throw std::runtime_error("getrusage failed while measuring peak RSS");
#if defined(__APPLE__)
  return static_cast<uint64_t>(usage.ru_maxrss);
#else
  return static_cast<uint64_t>(usage.ru_maxrss) * 1024;
#endif
#endif
}

int main(int argc, char** argv) {
  std::string vcf = "data/variants.vcf", method;
  int threads = (int)std::max(1u, std::thread::hardware_concurrency());
  int design_p = 0, k = 4;
  size_t par_threshold = 8192;
  for (int i = 1; i < argc; ++i) {
    std::string arg = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::runtime_error("missing value after " + arg);
      return argv[++i];
    };
    if (arg == "--vcf") vcf = next();
    else if (arg == "--method") method = next();
    else if (arg == "--threads") threads = atoi(next().c_str());
    else if (arg == "--design-p") design_p = atoi(next().c_str());
    else if (arg == "--k") k = atoi(next().c_str());
    else if (arg == "--par-threshold") par_threshold = (size_t)atoll(next().c_str());
    else throw std::runtime_error("unknown argument: " + arg);
  }
  if (method.empty()) throw std::runtime_error("--method is required");
  if (threads < 1 || k < 1) throw std::runtime_error("--threads and --k must be positive");
  if (design_p <= 0) design_p = std::max(threads, 8);

  Dataset data = load_vcf(vcf);
  std::unique_ptr<ThreadPool> pool;
  std::unique_ptr<Method> index;
  if (method == "full_scan") {
    index = std::make_unique<FullScan>(data.rows);
  } else if (method == "bptree") {
    index = std::make_unique<CompositeBPT>(data.rows);
  } else if (method == "clustered_bptree") {
    index = std::make_unique<ClusteredCompositeBPT>(data.rows);
  } else if (method == "lsm") {
    index = std::make_unique<LSMComposite>(data.rows);
  } else if (method == "bitmap") {
    index = std::make_unique<MultiIndexBitmap>(data.rows);
  } else if (method == "hash" || method == "proposed") {
    pool = std::make_unique<ThreadPool>(threads);
    PartitionPlan plan = method == "hash"
        ? plan_hash(data.rows, data.n_genes(), design_p)
        : plan_skew_aware(data.rows, data.n_genes(), design_p, k);
    std::string label = method == "hash" ? "Parallel hash-partition (skew-unaware)"
                                         : "PROPOSED: parallel skew-aware multi-attr";
    index = std::make_unique<PartitionedIndex>(data.rows, data.n_genes(), std::move(plan),
                                                pool.get(), label, par_threshold);
  } else {
    throw std::runtime_error("unknown method: " + method);
  }

  std::cout << "method,rows,build_ms,index_mb,clustered_data_copy_mb,peak_rss_mb\n";
  std::cout << '"' << index->label << "\"," << data.rows.size() << ','
            << index->build_ms << ',' << index->index_bytes() / 1e6 << ','
            << index->clustered_data_bytes() / 1e6 << ','
            << peak_rss_bytes() / 1e6 << '\n';
  return 0;
}
