#!/usr/bin/env python3
"""Cross-platform one-shot pipeline (Windows / macOS / Linux):
   compile -> generate data -> verify -> benchmark -> analyse.
   usage: python scripts/run_all.py [--rows 1000000] [--threads N]
"""
import argparse, os, shutil, subprocess, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
ap = argparse.ArgumentParser()
ap.add_argument("--rows", type=int, default=1_000_000)
ap.add_argument("--threads", type=int, default=os.cpu_count() or 1)
ap.add_argument("--seed", type=int, default=7,
                help="seed for the benchmark query workload")
a = ap.parse_args()

def run(cmd):
    print("\n$", " ".join(cmd), flush=True)
    r = subprocess.run(cmd)
    if r.returncode:
        sys.exit(r.returncode)

if not shutil.which("g++"):
    sys.exit("g++ not found. Linux/macOS: install build tools. Windows: use WSL (recommended) or MSYS2/MinGW-w64 (POSIX threads).")
os.makedirs("build", exist_ok=True)
exe = os.path.join("build", "bench.exe" if os.name == "nt" else "bench")
run(["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-pthread", "src/bench.cpp", "-o", exe])
if not os.path.exists("data/variants.vcf"):
    run([sys.executable, "scripts/gen_vcf.py", "--rows", str(a.rows), "--out", "data/variants.vcf"])
run([exe, "--vcf", "data/variants.vcf", "--threads", "4", "--par-threshold", "0",
     "--seed", str(a.seed), "--verify-only"])
run([exe, "--vcf", "data/variants.vcf", "--threads", str(a.threads), "--seed", str(a.seed), "--out", "results"])
run([sys.executable, "scripts/analyze.py"])
print("\nDone. Open results/summary.md and results/figures/*.png")
