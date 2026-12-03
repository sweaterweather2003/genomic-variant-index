#!/usr/bin/env python3
"""Reads results/*.csv written by build/bench and produces
   results/summary.md   (ranking, winners, speedups, honest caveats)
   results/figures/*.png
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = sys.argv[1] if len(sys.argv) > 1 else "results"
FIG = os.path.join(R, "figures")
os.makedirs(FIG, exist_ok=True)

lat = pd.read_csv(f"{R}/latency.csv")
build = pd.read_csv(f"{R}/build.csv")
thr = pd.read_csv(f"{R}/throughput.csv")
skew = pd.read_csv(f"{R}/skew_sweep.csv")
mod = pd.read_csv(f"{R}/scaling_model.csv")

PROP = [m for m in lat.method.unique() if m.startswith("PROPOSED: ")][0]
EXISTING = ["Full scan", "B+Tree (gene,pos)", "Clustered B+Tree (gene,pos)",
            "LSM-Tree (gene,pos)", "Multi-index + bitmap AND"]
methods = list(lat.method.unique())
existing_methods = [method for method in EXISTING if method in methods]
sets = list(lat.query_set.unique())
short = {PROP: "PROPOSED\nskew-aware parallel multi-attr",
         "Parallel hash-partition (skew-unaware)": "Parallel\nhash-partition",
         "Multi-index + bitmap AND": "Multi-index\n+bitmap AND"}
colors = {"Full scan": "#9e9e9e", "B+Tree (gene,pos)": "#5b8def", "LSM-Tree (gene,pos)": "#8e6bd8",
"Clustered B+Tree (gene,pos)": "#3b75b5",
          "Multi-index + bitmap AND": "#e0a030",
          "Parallel hash-partition (skew-unaware)": "#4cb89a", PROP: "#d62728"}

piv = lat.pivot(index="query_set", columns="method", values="mean_us").loc[sets, methods]
nthreads = int(thr.threads.iloc[0])

# ---------------------------------------------------------------- ranking
geo = np.exp(np.log(piv).mean())
wins = piv.idxmin(axis=1).value_counts()
rank = pd.DataFrame({"geomean_us": geo, "wins": [int(wins.get(m, 0)) for m in geo.index]}).sort_values("geomean_us")
best_existing = piv[existing_methods].min(axis=1)
best_existing_name = piv[existing_methods].idxmin(axis=1)
speed = (best_existing / piv[PROP])

# ---------------------------------------------------------------- figures
fig, ax = plt.subplots(figsize=(14, 6))
w = 0.8 / len(methods)
for i, m in enumerate(methods):
    ax.bar(np.arange(len(sets)) + i * w, piv[m].values, w, label=m, color=colors.get(m, "#444"))
ax.set_yscale("log")
ax.set_xticks(np.arange(len(sets)) + 0.4 - w / 2)
ax.set_xticklabels([s.replace("_", "\n", 1) for s in sets], fontsize=9)
ax.set_ylabel("mean latency per query (microseconds, log scale)")
ax.set_title("Retrieval latency by query family (lower is better)")
ax.legend(fontsize=8, ncol=2)
ax.grid(axis="y", alpha=.3)
plt.tight_layout(); plt.savefig(f"{FIG}/1_latency_by_query.png", dpi=140); plt.close()

fig, ax = plt.subplots(figsize=(9, 4.5))
order = rank.index.tolist()[::-1]
ax.barh([short.get(m, m).replace("\n", " ") for m in order], rank.loc[order, "geomean_us"],
        color=[colors.get(m, "#444") for m in order])
ax.set_xscale("log"); ax.set_xlabel("geometric-mean latency over the 7 query families (us, log)")
ax.set_title("Overall ranking (lower is better)")
for i, m in enumerate(order):
    ax.text(rank.loc[m, "geomean_us"] * 1.05, i, f"{rank.loc[m, 'geomean_us']:.1f} us", va="center", fontsize=8)
plt.tight_layout(); plt.savefig(f"{FIG}/2_overall_ranking.png", dpi=140); plt.close()

fig, ax = plt.subplots(figsize=(7.5, 4.5))
for P, ls in [(8, "-"), (16, "--"), (32, ":")]:
    for sch, c in [("hash(gene)", "#4cb89a"), ("skew-aware", "#d62728")]:
        d = skew[(skew.workers == P) & (skew.scheme == sch)]
        ax.plot(d.zipf_s, d.straggler_factor, ls, color=c, marker="o", ms=3, label=f"{sch}, {P} workers")
ax.set_xlabel("Zipf exponent s of gene popularity (0 = uniform, higher = more skewed)")
ax.set_ylabel("straggler factor (makespan / ideal)")
ax.set_title("Load balance under skew (1.0 = perfect)")
ax.grid(alpha=.3); ax.legend(fontsize=7, ncol=2)
plt.tight_layout(); plt.savefig(f"{FIG}/3_skew_load_balance.png", dpi=140); plt.close()

fig, axs = plt.subplots(1, 3, figsize=(14, 4.2))
for ax, qs, title in zip(axs, ["A_heavy_gene", "D_gene+multi_attr", "E_cohort_multi_attr"],
                         ["A: heavy-gene lookup", "D: gene + multi-attribute", "E: cohort-wide multi-attribute"]):
    for sch, c in [("hash(gene)", "#4cb89a"), ("skew-aware", "#d62728")]:
        d = mod[(mod.scheme == sch) & (mod.query_set == qs)].sort_values("workers")
        ax.plot(d.workers, d.modelled_us, marker="o", color=c, label=sch)
    ax.set_xscale("log", base=2); ax.set_xlabel("workers"); ax.set_ylabel("modelled latency (us)")
    ax.set_title(title); ax.grid(alpha=.3); ax.legend()
fig.suptitle("MODELLED parallel scaling (ideal scheduling of measured per-partition costs, no dispatch overhead)", fontsize=10)
plt.tight_layout(); plt.savefig(f"{FIG}/4_modelled_scaling.png", dpi=140); plt.close()

fig, ax = plt.subplots(figsize=(8, 4))
t = thr.set_index("method").loc[[m for m in methods if m in set(thr.method)]]
ax.bar([short.get(m, m).replace("\n", " ") for m in t.index], t.qps, color=[colors.get(m, "#444") for m in t.index])
ax.set_yscale("log"); ax.set_ylabel("queries / second (log)")
ax.set_title(f"Mixed-workload throughput, {nthreads} client thread(s)")
plt.xticks(rotation=25, ha="right", fontsize=8); plt.tight_layout()
plt.savefig(f"{FIG}/5_throughput.png", dpi=140); plt.close()

# ---------------------------------------------------------------- summary.md
L = []
L.append("# Benchmark summary (auto-generated by scripts/analyze.py)\n")
L.append(f"Client threads in this run: **{nthreads}**.  Times are mean microseconds per query "
         "(best of several repetitions per query, then averaged over the query family).\n")
L.append("## 1. Latency per query family (us, lower is better)\n")
hdr = "| Query family | " + " | ".join(methods) + " | fastest |"
L += [hdr, "|" + "---|" * (len(methods) + 2)]
for s in sets:
    row = piv.loc[s]
    cells = [f"**{row[m]:.1f}**" if m == row.idxmin() else f"{row[m]:.1f}" for m in methods]
    L.append(f"| {s} | " + " | ".join(cells) + f" | {row.idxmin()} |")
L.append("\n## 2. Overall ranking (geometric mean over query families)\n")
L += ["| Rank | Method | Geo-mean latency (us) | Families won |", "|---|---|---|---|"]
for i, (m, r) in enumerate(rank.iterrows(), 1):
    L.append(f"| {i} | {m} | {r.geomean_us:.1f} | {int(r.wins)} |")
best_existing_overall = next(m for m in rank.index if m in existing_methods)
L.append(f"\nBest **existing** method overall: **{best_existing_overall}** "
         f"({rank.loc[best_existing_overall, 'geomean_us']:.1f} us). "
         f"Proposed: {rank.loc[PROP, 'geomean_us']:.1f} us  ->  "
         f"**{rank.loc[best_existing_overall, 'geomean_us'] / rank.loc[PROP, 'geomean_us']:.1f}x faster** "
         "on the geometric mean.\n")
if nthreads == 1:
    L.append("> **Reading note (1 thread):** the two partitioned variants share the same clustered multi-attribute design and differ only in "
             "how load is balanced across workers, so with a single worker they are expected to be within noise of each other. "
             "Skew-awareness is a *parallel* property: see section 7 (load balance) and section 8 (modelled scaling), "
             "and re-run on a multi-core machine to measure it directly.\n")
L.append("## 3. Speed-up of the proposed index over the best *existing* method per family\n")
L += ["| Query family | Best existing method | its latency (us) | Proposed (us) | Speed-up |", "|---|---|---|---|---|"]
for s in sets:
    L.append(f"| {s} | {best_existing_name[s]} | {best_existing[s]:.1f} | {piv.loc[s, PROP]:.1f} | {speed[s]:.1f}x |")
L.append("\n## 4. Where the proposed index is NOT the fastest (honest caveats)\n")
any_loss = False
for s in sets:
    mn = piv.loc[s].idxmin()
    if mn != PROP:
        any_loss = True
        L.append(f"* **{s}**: fastest was *{mn}* at {piv.loc[s, mn]:.2f} us vs proposed {piv.loc[s, PROP]:.2f} us "
                 f"({piv.loc[s, PROP] / piv.loc[s, mn]:.2f}x of the winner).")
if not any_loss:
    L.append("* none")
L.append("\n## 5. Build cost and memory\n")
L += ["| Method | build (ms) | index (MB) | clustered data copy (MB) | detail |", "|---|---|---|---|---|"]
for _, r in build.iterrows():
    L.append(f"| {r.method} | {r.build_ms:.0f} | {r.index_mb:.1f} | {r.clustered_data_copy_mb:.1f} | {r.detail if isinstance(r.detail, str) else ''} |")
memory_path = f"{R}/memory.csv"
if os.path.exists(memory_path):
    memory = pd.read_csv(memory_path)
    L.append("\n### OS-measured peak RSS (isolated per-method process)\n")
    L.append("Includes the loaded dataset and index; unlike the structural estimates above, this is the process peak reported by the OS.\n")
    L += ["| Method | peak RSS (MB) | rows |", "|---|---:|---:|"]
    for _, r in memory.iterrows():
        L.append(f"| {r.method} | {r.peak_rss_mb:.1f} | {int(r.rows):,} |")
L.append("\n## 6. Throughput on the mixed workload (inter-query parallelism)\n")
L += ["| Method | threads | queries/s |", "|---|---|---|"]
for _, r in thr.iterrows():
    L.append(f"| {r.method} | {r.threads} | {r.qps:,.0f} |")
L.append("\n## 7. Skew sweep: straggler factor of partition loads (16 workers; 1.00 = perfect)\n")
sk = skew[skew.workers == 16].pivot(index=["zipf_s", "top_gene_share"], columns="scheme", values="straggler_factor").reset_index()
L += ["| Zipf s | top gene share (%) | hash(gene) | skew-aware |", "|---|---|---|---|"]
for _, r in sk.iterrows():
    L.append(f"| {r.zipf_s:.1f} | {r.top_gene_share:.1f} | {r['hash(gene)']:.2f}x | {r['skew-aware']:.2f}x |")
L.append("\n## 8. MODELLED parallel scaling (ideal scheduling of measured per-partition costs)\n")
L.append("*Not a wall-clock measurement.* Each query is split into per-partition tasks, every task is timed alone, "
         "and the finish time on P workers is computed with greedy list scheduling (no dispatch / memory-bandwidth overhead).\n")
for qs in ["A_heavy_gene", "D_gene+multi_attr", "E_cohort_multi_attr"]:
    L.append(f"\n**{qs}** (modelled us)\n")
    d = mod[mod.query_set == qs].pivot(index="workers", columns="scheme", values="modelled_us")
    L += ["| workers | hash(gene) | skew-aware |", "|---|---|---|"]
    for P, r in d.iterrows():
        L.append(f"| {P} | {r['hash(gene)']:.1f} | {r['skew-aware']:.1f} |")
open(f"{R}/summary.md", "w").write("\n".join(L) + "\n")
print("\n".join(L))
print(f"\nfigures written to {FIG}/")
