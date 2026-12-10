#!/usr/bin/env bash
set -euo pipefail

# Estimate correlations and bootstrap p-values for one subgroup.
if [[ $# -ne 2 ]]; then
  echo "Usage: bash network_analysis/run_fastspar.sh <otu_table.tsv> <new_output_directory>" >&2
  exit 2
fi
for command in fastspar fastspar_bootstrap fastspar_pvalues parallel; do
  command -v "$command" >/dev/null || { echo "Missing command: $command" >&2; exit 1; }
done
input="$(cd -- "$(dirname -- "$1")" && pwd)/$(basename -- "$1")"
[[ -f "$input" ]] || { echo "Input table not found: $input" >&2; exit 1; }
# Keep each subgroup in a new directory to preserve existing results.
[[ ! -e "$2" ]] || { echo "Output path already exists: $2" >&2; exit 1; }
mkdir -p -- "$2"
cd -- "$2"
fastspar --otu_table "$input" --correlation median_correlation.tsv --covariance median_covariance.tsv

mkdir bootstrap_counts
fastspar_bootstrap --otu_table "$input" --number 1000 --prefix bootstrap_counts/fake_data

mkdir bootstrap_correlation
parallel --halt soon,fail=1 fastspar --otu_table {} --correlation bootstrap_correlation/cor_{/} --covariance bootstrap_correlation/cov_{/} -i 5 ::: bootstrap_counts/*

fastspar_pvalues --otu_table "$input" --correlation median_correlation.tsv --prefix bootstrap_correlation/cor_fake_data_ --permutations 1000 --outfile pvalues.tsv
