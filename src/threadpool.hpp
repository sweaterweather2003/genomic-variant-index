// threadpool.hpp - minimal fork/join pool.
// parallel_for(n, fn) hands out task indices 0..n-1 dynamically through an atomic
// counter (morsel-style scheduling: fast workers simply grab more tasks), and the
// calling thread participates, so `threads` == total degree of parallelism.
#pragma once
#include <atomic>
#include <condition_variable>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>

namespace gv {

class ThreadPool {
 public:
  explicit ThreadPool(int threads) : threads_(std::max(1, threads)) {
    for (int i = 1; i < threads_; ++i) workers_.emplace_back([this] { loop(); });
  }
  ~ThreadPool() {
    { std::lock_guard<std::mutex> lk(m_); stop_ = true; }
    cv_work_.notify_all();
    for (auto& t : workers_) t.join();
  }
  int threads() const { return threads_; }

  void parallel_for(int n, const std::function<void(int)>& fn) {
    if (n <= 0) return;
    if (workers_.empty() || n == 1) { for (int i = 0; i < n; ++i) fn(i); return; }
    std::lock_guard<std::mutex> serial(call_m_);  // one parallel region at a time
    {
      std::lock_guard<std::mutex> lk(m_);
      fn_ = fn; n_ = n; next_.store(0); pending_.store(n); started_ = 0; ++gen_;
    }
    cv_work_.notify_all();
    run(fn, n);
    std::unique_lock<std::mutex> lk(m_);
    cv_done_.wait(lk, [&] {
      return pending_.load() == 0 && started_ == (int)workers_.size() && active_ == 0;
    });
  }

 private:
  void run(const std::function<void(int)>& fn, int n) {
    for (;;) {
      int i = next_.fetch_add(1);
      if (i >= n) break;
      fn(i);
      if (pending_.fetch_sub(1) == 1) {
        std::lock_guard<std::mutex> lk(m_);
        cv_done_.notify_all();
      }
    }
  }
  void loop() {
    uint64_t seen = 0;
    for (;;) {
      const std::function<void(int)>* fn;
      int n;
      {
        std::unique_lock<std::mutex> lk(m_);
        cv_work_.wait(lk, [&] { return stop_ || gen_ != seen; });
        if (stop_) return;
        seen = gen_; fn = &fn_; n = n_; ++started_; ++active_;
        cv_done_.notify_all();
      }
      run(*fn, n);
      {
        std::lock_guard<std::mutex> lk(m_);
        --active_;
        cv_done_.notify_all();
      }
    }
  }

  int threads_;
  std::vector<std::thread> workers_;
  std::mutex m_, call_m_;
  std::condition_variable cv_work_, cv_done_;
  std::function<void(int)> fn_;
  int n_ = 0, active_ = 0;
  int started_ = 0;
  uint64_t gen_ = 0;
  bool stop_ = false;
  std::atomic<int> next_{0}, pending_{0};
};

}  // namespace gv
