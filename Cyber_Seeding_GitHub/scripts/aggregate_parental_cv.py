#!/usr/bin/env python3
"""Rebuild the verified DeepG×E components of maize Supplemental Table S7."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


DEEP = "DeepG×E"
MODELS = {DEEP, "GBLUP", "Random forest"}
TRAITS = {"DTT", "PH", "EW"}
ENV_MAP = {"ENV1": "BJ", "ENV2": "HN", "ENV3": "HeB", "ENV4": "JL", "ENV5": "LN"}
KEYS = ["Trait", "Environment"]


def rebuild(folds, archive):
    detail = folds.rename(columns={"Phenotype": "Trait"}).copy()
    detail["Environment"] = detail.ENV.map(ENV_MAP)
    group = detail.groupby(KEYS)
    if (len(detail) != 75 or group.ngroups != 15 or set(detail.Trait) != TRAITS
            or detail.Environment.isna().any() or not group.Fold.agg(lambda x: set(x) == {1, 2, 3, 4, 5}).all()):
        raise ValueError("Expected five distinct DeepG×E folds for each of 15 trait–environment combinations.")
    if (not np.isfinite(detail[["MSE", "RMSE", "PCC"]]).all().all() or (detail.MSE < 0).any()
            or not np.allclose(np.sqrt(detail.MSE), detail.RMSE, rtol=0, atol=1e-8)):
        raise ValueError("Fold-level MSE, RMSE or PCC is invalid.")
    detail["RMSE_recalculated"] = np.sqrt(detail.MSE)
    summaries = detail.groupby(KEYS, as_index=False).agg(
        PCC_recalculated=("PCC", "mean"), MSE_fold_mean=("MSE", "mean"),
        RMSE_fold_mean=("RMSE_recalculated", "mean"),
    )
    summaries["sqrt_of_mean_fold_MSE"] = np.sqrt(summaries.MSE_fold_mean)

    if (len(archive) != 45 or archive.duplicated(["Model", *KEYS]).any()
            or set(archive.Model) != MODELS or set(archive.Trait) != TRAITS
            or set(archive.Environment) != set(ENV_MAP.values())
            or not np.isfinite(archive[["PCC", "RMSE"]]).all().all()
            or (archive.PCC.abs() > 1).any() or (archive.RMSE < 0).any()):
        raise ValueError("Expected valid model summaries for the three models, three traits and five environments.")

    deep_rows = archive.Model.eq(DEEP)
    checked = archive.loc[deep_rows, [*KEYS, "PCC", "RMSE"]].merge(
        summaries, on=KEYS, how="left", validate="one_to_one",
    ).rename(columns={"PCC": "PCC_archived", "RMSE": "RMSE_archived"})
    if (not np.allclose(checked.PCC_archived, checked.PCC_recalculated, rtol=0, atol=.0000501)
            or not np.allclose(checked.RMSE_archived, checked.sqrt_of_mean_fold_MSE, rtol=0, atol=.0000501)):
        raise ValueError("Fold aggregates and archived values no longer verify the environment mapping.")
    if len(checked) != 15:
        raise ValueError("Expected 15 archived DeepG×E summaries.")

    revised = archive.copy()
    revised.loc[deep_rows, "RMSE"] = checked.RMSE_fold_mean.to_numpy()
    ear_weight = revised.loc[deep_rows & revised.Trait.eq("EW"), ["Environment", "PCC", "RMSE"]].rename(
        columns={"Environment": "env", "PCC": "parental_cv_PCC", "RMSE": "parental_cv_RMSE_g"},
    )
    model_stats = revised.groupby("Model", as_index=False).PCC.agg(["min", "max", "mean"])
    mean_rmse = revised.groupby(["Model", "Trait"], as_index=False).RMSE.mean().rename(columns={"RMSE": "mean_RMSE"})
    return {
        "parental_cv_performance_full.tsv": revised,
        "parental_DeepGxE_cv_EW.tsv": ear_weight,
        "DeepGxE_fold_reconciliation.tsv": checked,
        "parental_PCC_model_summary.tsv": model_stats,
        "parental_mean_RMSE_by_model_trait.tsv": mean_rmse,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folds", type=Path, required=True)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    results = rebuild(pd.read_csv(args.folds, encoding="utf-8-sig"), pd.read_csv(args.archive, sep="\t"))
    args.output.mkdir(parents=True, exist_ok=True)
    for name, table in results.items():
        table.to_csv(args.output / name, sep="\t", index=False, float_format="%.12g")
    print("Recalculated mean fold RMSE for 15 DeepG×E trait–environment combinations.")


if __name__ == "__main__":
    main()
