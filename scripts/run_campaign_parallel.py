#!/usr/bin/env python3
"""
Master Parallel Orchestrator for Random Wave Array Simulation Campaign.
Spawns parallel headless MATLAB worker processes on Apple Silicon.
Supports graceful checkpointing (skips completed .mat files).
"""

import os
import sys
import subprocess
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import time

MATLAB_BIN = "/Applications/MATLAB_R2022b.app/bin/matlab"
REPO_DIR = "/Users/tripp/D/Code/random-array-wave-spectra"
SCRIPTS_DIR = os.path.join(REPO_DIR, "scripts")
DATA_DIR = os.path.join(REPO_DIR, "data", "campaign")

def run_matlab_job(job):
    """
    Executes a single scale simulation job in headless MATLAB.
    job = (case_type, subcase, N, scale_idx, out_dir, waveFieldEns, particleEns)
    """
    case_type, subcase, N, scale_idx, out_dir, waveFieldEns, particleEns = job
    os.makedirs(out_dir, exist_ok=True)
    mat_filename = f"{case_type}_{subcase}_N{N:02d}_scale_{scale_idx:02d}.mat"
    mat_filepath = os.path.join(out_dir, mat_filename)

    # Checkpoint check: skip if already computed and valid (> 1 KB)
    if os.path.exists(mat_filepath) and os.path.getsize(mat_filepath) > 1024:
        return f"[SKIP] Already exists: {mat_filename}"

    cmd_matlab = (
        f"addpath('{SCRIPTS_DIR}'); "
        f"run_single_scale_simulation('{case_type}', '{subcase}', {N}, {scale_idx}, "
        f"'{out_dir}', 'waveFieldEnsemble', {waveFieldEns}, 'particleEnsemble', {particleEns});"
    )

    cmd = [MATLAB_BIN, "-batch", cmd_matlab]
    t0 = time.time()
    try:
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True)
        dt = time.time() - t0
        return f"[DONE] {mat_filename} in {dt:.1f}s"
    except subprocess.CalledProcessError as e:
        return f"[ERROR] {mat_filename} failed: {e.stderr or e.stdout}"

def generate_suite_jobs(suite_id, waveFieldEns=30, particleEns=100):
    jobs = []
    
    if suite_id in (1, 'all'):
        out_dir = os.path.join(DATA_DIR, "suite1_generalization")
        # 1A: Spreading Width Sweeps (cos2, cos6, cos20 for N=4, 7)
        # Pruned to scales 1..9 (l* up to 1.0) to focus compute on physical collapse & transition
        for spread in ['cos2', 'cos6', 'cos20']:
            for N in [4, 7]:
                for scale_idx in range(1, 10):
                    jobs.append(('spread', spread, N, scale_idx, out_dir, waveFieldEns, particleEns))
                    
        # 1B: Period Sweeps (4s, 10s, 14s for N=4, 7; 6s is baseline in 1A)
        for Tp in [4, 10, 14]:
            for N in [4, 7]:
                for scale_idx in range(1, 10):
                    jobs.append(('period', Tp, N, scale_idx, out_dir, waveFieldEns, particleEns))

    if suite_id in (2, 'all'):
        out_dir = os.path.join(DATA_DIR, "suite2_complex_seas")
        # 2A: Crossing Seas (60 deg and 90 deg)
        for cross in ['cross60', 'cross90']:
            for N in [4, 7]:
                for scale_idx in range(1, 12):
                    jobs.append(('crossing', cross, N, scale_idx, out_dir, waveFieldEns, particleEns))

        # 2B: Mixed Swell + Wind-Sea
        for N in [4, 7]:
            for scale_idx in range(1, 12):
                jobs.append(('mixed', 'swell_wind', N, scale_idx, out_dir, waveFieldEns, particleEns))

        # 2C: High-Frequency Bimodal Spread (Ewans style)
        for N in [4, 7]:
            for scale_idx in range(1, 12):
                jobs.append(('bimodal', 'ewans', N, scale_idx, out_dir, waveFieldEns, particleEns))

    if suite_id in (3, 'all'):
        out_dir = os.path.join(DATA_DIR, "suite3_reference_benchmarks")
        # Reference Deterministic Arrays
        # Regular pentagon (N=5) and heptagon (N=7)
        for N, geom in [(5, 'regular_polygon'), (7, 'regular_polygon'), (7, 'centered_circle'), (4, 'linear')]:
            for scale_idx in range(1, 10):
                jobs.append(('reference', geom, N, scale_idx, out_dir, waveFieldEns, particleEns))

    return jobs

def main():
    parser = argparse.ArgumentParser(description="Run parallel MATLAB simulation campaign")
    parser.add_argument("--suite", type=str, default="1", choices=["1", "2", "3", "all"],
                        help="Suite to run (1: Generalization, 2: Complex Seas, 3: Benchmarks, all)")
    parser.add_argument("--workers", type=int, default=6, help="Number of concurrent MATLAB processes")
    parser.add_argument("--waves", type=int, default=30, help="Wave field realizations (default: 30)")
    parser.add_argument("--configs", type=int, default=100, help="Array configurations (default: 100)")
    parser.add_argument("--dry-run", action="store_true", help="Print job queue and exit")
    args = parser.parse_args()

    suite_arg = int(args.suite) if args.suite.isdigit() else args.suite
    jobs = generate_suite_jobs(suite_arg, waveFieldEns=args.waves, particleEns=args.configs)

    print(f"============================================================")
    print(f" Random Wave Array Simulation Campaign - Suite {args.suite}")
    print(f" Total Jobs Queued: {len(jobs)} | Workers: {args.workers}")
    print(f" Waves per job: {args.waves} | Configs per job: {args.configs}")
    print(f"============================================================")

    if args.dry_run:
        for i, j in enumerate(jobs[:10], 1):
            print(f"Sample Job {i:02d}: {j[:4]}")
        print(f"... and {len(jobs)-10} more.")
        return

    t_start = time.time()
    completed = 0
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        futures = {executor.submit(run_matlab_job, j): j for j in jobs}
        for future in as_completed(futures):
            res = future.result()
            completed += 1
            print(f"[{completed}/{len(jobs)}] {res}")

    total_time = time.time() - t_start
    print(f"\n[COMPLETE] All {len(jobs)} jobs finished in {total_time/3600:.2f} hours.")

if __name__ == "__main__":
    main()
