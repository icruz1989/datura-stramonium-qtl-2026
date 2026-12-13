#!/usr/bin/env python3
"""Rebuild analysis inputs and manuscript results in a checkout of this repository."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess

import pandas as pd

from analysis.prepare_data import prepare
from analysis.regional_results import build_class_key, mark_evidence, positional_test, summarize_profiles, write_peak_tables
from analysis.fitness_and_descriptives import phenotype_statistics, temporal_fitness
from analysis.validate_results import verify, verify_source_files

PROJECT = Path(__file__).resolve().parent
REF = PROJECT / "data" / "reference"


def analyze(out, inputs, scan=None, permutation_evidence=False):
    field, _, plant, herb = inputs
    results = out / "tables"
    results.mkdir(parents=True,exist_ok=True)
    old_peaks = pd.read_csv(REF / "top_lod_regions.csv")
    peaks_file = scan / "top_lod_regions.csv" if scan else REF / "top_lod_regions.csv"
    calls_file = scan / "regional_genotypes.csv" if scan else REF / "regional_genotypes.csv"
    peaks = build_class_key(pd.read_csv(peaks_file),old_peaks)
    peaks = mark_evidence(peaks,old_peaks,REF,scan if permutation_evidence else None)
    calls = pd.read_csv(calls_file)
    phenotypes = pd.concat([plant,herb],axis=1)
    profiles = summarize_profiles(peaks,calls,phenotypes,results)
    write_peak_tables(peaks,results)
    genetic_map = pd.read_csv(out / "inputs" / "linkage_map.csv")
    positional = positional_test(peaks,genetic_map,results)
    phenotype_statistics(field, plant, herb, results, PROJECT / "docs" / "data_dictionary.csv")
    fitness = temporal_fitness(field,plant,herb,results)
    return verify(PROJECT,(profiles,fitness,positional),inputs,out,scan)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode",choices=["archived","genome"],default="archived",
                        help="Use archived QTL maxima/genotypes, or rerun genome scans with R/qtl2.")
    parser.add_argument("--out",type=Path,help="Write results here (default: build/<mode>).")
    parser.add_argument("--cores",type=int,default=2,help="Cores for R/qtl2.")
    parser.add_argument("--permutations",type=int,default=1000,
                        help="Genome-scan permutations per phenotype. Use 0 for a scan check.")
    parser.add_argument("--permutation-scope", choices=["all","primary-qtl"], default="all",
                        help="Run fresh permutations for all traits or only the two reported QTL traits.")
    args = parser.parse_args()
    if args.cores < 1 or args.permutations < 0:
        parser.error("cores must be positive and permutations nonnegative")
    if args.mode == "genome" and shutil.which("Rscript") is None:
        parser.error("Rscript is required for genome mode. See README.md.")
    out = (args.out or PROJECT / "build" / args.mode).resolve()
    out.mkdir(parents=True,exist_ok=True)
    if (out / "verification.json").exists():
        (out / "verification.json").unlink()
    verify_source_files(PROJECT)
    print("Rebuilding field phenotypes and marker inputs",flush=True)
    inputs = prepare(PROJECT,out / "inputs")
    scan = None
    if args.mode == "genome":
        scan = out / "scan"
        if scan.exists():
            for table in scan.glob("*_thresholds_alpha_*.csv"):
                table.unlink()
            for table in scan.glob("*_peaks_alpha_*.csv"):
                table.unlink()
            for table in scan.glob("*_permutation_maxima.*"):
                table.unlink()
        env = dict(os.environ)
        for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
            env.setdefault(key,"1")
        subprocess.run(
            ["Rscript","--vanilla",str(PROJECT / "analysis" / "scan_qtl.R"),
             str(out/"inputs"),str(scan),str(args.permutations),str(args.cores),args.permutation_scope],
            env=env,check=True,
        )
    report = analyze(out,inputs,scan,permutation_evidence=args.permutations>0)
    config = {"mode":args.mode,"genome_scan_permutations":args.permutations if scan else None,
              "genome_scan_cores":args.cores if scan else None,
              "permutation_scope":args.permutation_scope if scan else None}
    (out / "run_config.json").write_text(json.dumps(config,indent=2)+"\n",encoding="utf-8")
    print(f"Verified {report['retained_profiles']} profiles, {report['n_primary_fitness_models']} models, "
          f"and {report['markers_retained']:,} markers. Tables: {out / 'tables'}")


if __name__ == "__main__":
    main()
