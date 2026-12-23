#!/usr/bin/env python3
"""Reproduce timing, parental CV, hybrid enrichment, and W1 field-phenotype outputs."""

import argparse
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("reproduced"),
                        help="Destination for the newly computed tables and figures.")
    output = parser.parse_args().output.resolve()
    root = Path(__file__).resolve().parent
    data = root / "data"
    scripts = root / "scripts"
    parental = output / "parental_cv"
    hybrid = data / "hybrid"
    commands = [
        [scripts / "analyze_operation_time.py", "--input", data / "timing/Operation_Time_Converted_Seconds.csv",
         "--output", output / "timing"],
        [scripts / "aggregate_parental_cv.py", "--folds", data / "parental/DeepGxE_fold_metrics.csv",
         "--archive", data / "parental/parental_cv_performance_archived.tsv", "--output", parental],
        [scripts / "run_maize_dtt_sensitivity.py", "--input", hybrid / "summary_results-6210.txt",
         "--output", output / "hybrid", "--parental-ew-cv", parental / "parental_DeepGxE_cv_EW.tsv",
         "--archived-negative-reference", hybrid / "archived_negative_DTT_enrichment.tsv",
         "--web-panel", hybrid / "Figure5A_web_ranking.png",
         "--web-score-reference", hybrid / "web_display_reference.tsv"],
        [scripts / "analyze_w1_observed_traits.py", "--input", hybrid / "summary_results-6210.txt",
         "--ranking-reference", output / "hybrid/tables/candidate_scores_ranks_and_groups.tsv",
         "--output", output / "w1_observed_traits"],
    ]
    for command in commands:
        subprocess.run([sys.executable, *map(str, command)], check=True)


if __name__ == "__main__":
    main()
