#!/usr/bin/env python3
"""Recalculate the Cyber Seeding maize selection index and DTT sensitivity.

Input: original stacked env/sample/DTT/PH/EW/label table (TSV or CSV).
All statistics use the measured and predicted values in the input.
No model training or simulated replacement data are used.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import itertools
import json
import math
import platform
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from scipy import stats
import scipy


ENVS = ["BJ", "HeB", "HN", "JL", "LN"]
TRAITS = ["DTT", "PH", "EW"]
SCENARIOS = {
    "W1": np.array([0.3, 0.2, 0.5]),
    "W2": np.array([0.0, 0.2, 0.5]),
    "W3": np.array([-0.3, 0.2, 0.5]),
}
SCENARIO_LABELS = {"W1": "+0.3", "W2": "0", "W3": "−0.3"}
PCTS = [10, 12, 14, 16, 18, 20]
TAILS = ["Top", "Bottom"]
TOP_COLOR = "#B4413C"
BOTTOM_COLOR = "#187E94"
TOP_CMAP = LinearSegmentedColormap.from_list("top", ["#FCEBE7", "#DF8880", "#972B2D"])
BOTTOM_CMAP = LinearSegmentedColormap.from_list("bottom", ["#EAF5F7", "#68B4C4", "#0D546A"])
PCC_CMAP = LinearSegmentedColormap.from_list("pcc", ["#EEF1F9", "#91A1CA", "#234B83"])
NORM_COLS = [trait + "_norm" for trait in TRAITS]


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", required=True, type=Path, help="Original combined prediction/observation table.")
    ap.add_argument("--output", required=True, type=Path, help="Destination for tables, figures and audit files.")
    ap.add_argument("--prediction-label", default="DeepGxE")
    ap.add_argument("--observed-label", default="Observed")
    ap.add_argument("--expected-n", default=6210, type=int)
    ap.add_argument("--parental-ew-cv", type=Path,
                    help="Optional five-environment parental DeepGxE EW cross-validation summary from Supplemental Table S7.")
    ap.add_argument("--archived-negative-reference", type=Path,
                    help="Optional original 60-row enrichment table for sign-direction auditing.")
    ap.add_argument("--web-panel", type=Path,
                    help="Optional cropped real Figure 5A screenshot; enables complete Figure 5 export.")
    ap.add_argument("--web-score-reference", type=Path,
                    help="Optional TSV of displayed rank, hybrid, display_score for score-range audit.")
    ap.add_argument("--dpi", default=600, type=int)
    return ap.parse_args()


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as fp:
        for chunk in iter(lambda: fp.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_data(path, prediction_label, observed_label, expected_n):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig") as fp:
        header = fp.readline().rstrip("\r\n")
        first = fp.readline().rstrip("\r\n")
    sep = "\t" if "\t" in header else ","
    # The archived table is an R export with an extra unnamed row-number field.
    difference = len(first.split(sep)) - len(header.split(sep))
    if difference not in (0, 1):
        raise ValueError("Header and data row widths are inconsistent.")
    if difference == 1 and not first.split(sep, 1)[0].strip('"').isdigit():
        raise ValueError("Extra leading field does not appear to be a row number.")
    df = pd.read_csv(path, sep=sep, index_col=0 if difference == 1 else None,
                     encoding="utf-8-sig", low_memory=False)
    if "sample" not in df.columns and "hybrid" in df.columns:
        df = df.rename(columns={"hybrid": "sample"})
    required = ["env", "sample", "label", *TRAITS]
    missing = set(required) - set(df.columns)
    if missing:
        raise ValueError(f"Missing required input columns: {sorted(missing)}")
    source = df[required].copy()
    for col in ["env", "sample", "label"]:
        if source[col].isna().any():
            raise ValueError(f"Missing identifier in column {col}.")
        source[col] = source[col].astype(str).str.strip()
        if source[col].eq("").any():
            raise ValueError(f"Empty identifier in column {col}.")
    label_counts = source["label"].value_counts().to_dict()
    source = source[source.label.isin([prediction_label, observed_label])].copy()
    for trait in TRAITS:
        num = pd.to_numeric(source[trait], errors="coerce")
        invalid = source[trait].notna() & num.isna()
        if invalid.any():
            examples = source.loc[invalid, trait].astype(str).unique()[:4]
            raise ValueError(f"Non-numeric data in {trait}: {examples.tolist()}")
        source[trait] = num.replace([np.inf, -np.inf], np.nan)
    if source.duplicated(["env", "sample", "label"]).any():
        raise ValueError("Duplicated (environment, hybrid, label) records.")
    predicted = source[source.label.eq(prediction_label)].drop(columns="label")
    observed = source[source.label.eq(observed_label)].drop(columns="label")
    if predicted.empty or observed.empty:
        raise ValueError("Prediction or observation label not found.")
    for name, frame in [("prediction", predicted), ("observation", observed)]:
        if set(frame.env) != set(ENVS):
            raise ValueError(f"Expected five environments in {name}: {ENVS}")
    if predicted[TRAITS].isna().any().any():
        raise ValueError("Predicted trait data must be complete for all candidates.")
    n_by_id = predicted.groupby("sample")["env"].nunique()
    if len(n_by_id) != expected_n or not n_by_id.eq(len(ENVS)).all():
        raise ValueError("The prediction universe is not the required complete five-environment panel.")
    if not set(observed["sample"]).issubset(set(predicted["sample"])):
        raise ValueError("Observed IDs outside the fixed prediction universe.")
    return (predicted.rename(columns={"sample": "hybrid"}),
            observed.rename(columns={"sample": "hybrid"}), label_counts)


def rounded_count(n, pct):
    return max(1, int(math.floor(n * pct / 100.0 + 0.5)))


def normalize(frame, source, env):
    """Increasing min-max for all traits. Direction is applied only in signed weights."""
    frame = frame.copy()
    parameters = []
    for trait in TRAITS:
        vector = frame[trait].to_numpy(dtype=float)
        if not np.isfinite(vector).all():
            raise ValueError(f"Incomplete values for normalization: {source}/{env}/{trait}")
        lower, upper = float(vector.min()), float(vector.max())
        constant = np.isclose(lower, upper, rtol=0, atol=1e-12)
        frame[trait + "_norm"] = 0.5 if constant else (vector - lower) / (upper - lower)
        parameters.append({"source": source, "environment": env, "trait": trait, "n": len(frame),
                           "min": lower, "max": upper, "constant_trait": bool(constant)})
    return frame, parameters


def rank(frame, weights):
    frame = frame.copy()
    frame["score"] = frame[NORM_COLS].to_numpy() @ (weights / np.abs(weights).sum())
    frame = frame.sort_values(["score", "hybrid"], ascending=[False, True],
                              kind="mergesort", ignore_index=True)
    frame["rank"] = np.arange(1, len(frame) + 1)
    return frame


def selected_ids(ranked, k, tail):
    return set(ranked.hybrid.iloc[:k] if tail == "Top" else ranked.hybrid.iloc[-k:])


def assign_groups(ranked, k):
    group = np.full(len(ranked), "Middle", dtype=object)
    group[:k] = "Top"
    group[-k:] = "Bottom"
    return group


def adjust_bh(values):
    values = np.asarray(values, dtype=float)
    if len(values) == 0 or not np.isfinite(values).all():
        raise ValueError("BH requires nonempty finite P values.")
    order = np.argsort(values, kind="stable")
    back = np.minimum.accumulate((values[order] * len(values) / np.arange(1, len(values) + 1))[::-1])[::-1]
    q = np.empty(len(values))
    q[order] = np.minimum(1.0, back)
    return q


def calculate_enrichment(pred_rankings, obs_rankings, scenario_ids, pcts, n, membership=False):
    rows, member_rows = [], []
    for scheme in scenario_ids:
        predicted = pred_rankings[scheme]
        for env in ENVS:
            observed = obs_rankings[(scheme, env)]
            ne = len(observed)
            for pct in pcts:
                k, m = rounded_count(n, pct), rounded_count(ne, pct)
                if 2 * m > ne or 2 * k > n:
                    raise ValueError("Top and Bottom sets would overlap within a ranking.")
                for tail in TAILS:
                    hits = selected_ids(predicted, k, tail) & selected_ids(observed, m, tail)
                    h = len(hits)
                    expected = k * m / n
                    p = float(stats.hypergeom.sf(h - 1, n, m, k))
                    rows.append({
                        "scenario": scheme, "env": env, "selection_pct": pct, "target": tail,
                        "population_n": n, "observed_complete_n": ne, "predicted_selected_k": k,
                        "observed_target_m": m, "overlap_h": h, "overlap_rate_pct": 100 * h / k,
                        "observed_target_recall_pct": 100 * h / m,
                        "expected_random_overlap_count": expected,
                        "expected_random_overlap_rate_pct": 100 * m / n,
                        "enrichment_fold": h / expected,
                        "hypergeom_exact_one_sided_p": p,
                    })
                    if membership and pct == 10:
                        member_rows.extend((scheme, env, tail, uid) for uid in sorted(hits))
    result = pd.DataFrame(rows)
    result["BH_q"] = adjust_bh(result["hypergeom_exact_one_sided_p"])
    assert (result.overlap_h <= result.predicted_selected_k).all()
    assert (result.overlap_h <= result.observed_target_m).all()
    members = pd.DataFrame(member_rows, columns=["scenario", "env", "target", "hybrid"])
    return result, members


def candidate_comparisons(rank_table, pred_rankings, n):
    schemes = list(SCENARIOS)
    corr = rank_table[[f"{s}_rank" for s in schemes]].corr(method="spearman")
    corr.index = schemes
    corr.columns = schemes
    k = rounded_count(n, 10)
    rows = []
    for a, b in itertools.combinations(schemes, 2):
        h_top = len(selected_ids(pred_rankings[a], k, "Top") & selected_ids(pred_rankings[b], k, "Top"))
        h_bottom = len(selected_ids(pred_rankings[a], k, "Bottom") & selected_ids(pred_rankings[b], k, "Bottom"))
        rows.append({"scenario_a": a, "scenario_b": b, "candidates_n": n, "k": k,
                     "spearman_rho": float(corr.loc[a, b]),
                     "top_overlap_n": h_top, "top_overlap_pct": 100 * h_top / k,
                     "bottom_overlap_n": h_bottom, "bottom_overlap_pct": 100 * h_bottom / k})
    return corr, pd.DataFrame(rows)


def hybrid_metrics(predicted, observed):
    paired = predicted.merge(observed, on=["env", "hybrid"], suffixes=("_pred", "_obs"),
                             how="inner", validate="one_to_one")
    rows = []
    for env in ENVS:
        part = paired[paired.env.eq(env)]
        for trait in TRAITS:
            valid = part[[trait + "_pred", trait + "_obs"]].dropna()
            yhat, y = (valid[c].to_numpy() for c in [trait + "_pred", trait + "_obs"])
            if len(y) < 2:
                raise ValueError(f"Insufficient observations for {env}/{trait}")
            error = yhat - y
            mse = np.mean(error ** 2)
            pcc = float(stats.pearsonr(yhat, y).statistic) if np.std(yhat) > 0 and np.std(y) > 0 else np.nan
            rows.append({"env": env, "trait": trait, "matched_n": len(y), "PCC": pcc,
                         "RMSE": np.sqrt(mse), "predicted_mean": yhat.mean(), "observed_mean": y.mean(),
                         "prediction_minus_observation_bias": error.mean(),
                         "predicted_SD": yhat.std(ddof=1), "observed_SD": y.std(ddof=1),
                         "squared_bias_fraction_of_MSE": error.mean() ** 2 / mse if mse else 0.0})
    return pd.DataFrame(rows)


def audit_archived(reference, pred_rankings, obs_rankings, n):
    recalculated, _ = calculate_enrichment(pred_rankings, obs_rankings, ["W3"], PCTS, n)
    key = ["env", "selection_pct", "target"]
    archived = pd.read_csv(reference, sep="\t")
    if len(archived) != 60 or archived.duplicated(key).any():
        raise ValueError("Archived baseline is not a unique 60-comparison table.")
    merged = recalculated.merge(archived, on=key, suffixes=("_W3", "_archived"),
                                validate="one_to_one")
    if len(merged) != 60:
        raise ValueError("Archived comparison keys differ from W3.")
    ints = ["population_n", "observed_complete_n", "predicted_selected_k",
            "observed_target_m", "overlap_h"]
    for col in ints:
        if not (merged[col + "_W3"] == merged[col + "_archived"]).all():
            raise ValueError(f"The archived negative-direction result differs for {col}.")
    for col in ["overlap_rate_pct", "enrichment_fold", "hypergeom_exact_one_sided_p"]:
        if not np.allclose(merged[col + "_W3"], merged[col + "_archived"], rtol=1e-9, atol=1e-200):
            raise ValueError(f"The archived negative-direction result differs for {col}.")
    if "BH_FDR_q_across_60_tests" in merged:
        np.testing.assert_allclose(merged["BH_q"], merged["BH_FDR_q_across_60_tests"],
                                   rtol=1e-9, atol=1e-200)
    out = merged[key + ["overlap_h_W3", "overlap_h_archived",
                        "enrichment_fold_W3", "enrichment_fold_archived"]].copy()
    out["matched"] = out.overlap_h_W3.eq(out.overlap_h_archived)
    return out


def audit_web(reference, pred_rankings):
    ref = pd.read_csv(reference, sep="\t")
    model = pred_rankings["W1"][["rank", "hybrid", "score"]].copy()
    out = ref.merge(model, on="hybrid", suffixes=("_web", "_W1"), validate="one_to_one")
    if len(out) != len(ref):
        raise ValueError("Web screenshot rows could not be matched.")
    out["recalculated_score_x100"] = 100 * out.score
    out["score_matches_2_decimals"] = out.recalculated_score_x100.round(2).eq(out.display_score)
    out["rank_matches"] = out.rank_web.eq(out.rank_W1)
    if not (out.score_matches_2_decimals & out.rank_matches).all():
        raise ValueError("Original positive-weight screenshot does not match W1 scores or order.")
    return out


def save_table(df, folder, name, index=False):
    df.to_csv(folder / name, sep="\t", index=index, float_format="%.12g")


def panel_letter(ax, letter, x=-0.10, y=1.10):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=14, fontweight="bold",
            va="bottom", ha="left", clip_on=False)


def annotated_heatmap(ax, values, rows, cols, cmap, norm, formatter, text_size=9):
    array = np.asarray(values, dtype=float)
    image = ax.imshow(array, cmap=cmap, norm=norm, aspect="auto", interpolation="nearest")
    ax.set_xticks(np.arange(len(cols)), cols)
    ax.set_yticks(np.arange(len(rows)), rows)
    ax.tick_params(length=0, pad=4)
    ax.set_xticks(np.arange(-0.5, len(cols), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(rows), 1), minor=True)
    ax.grid(which="minor", color="white", lw=1.5)
    ax.tick_params(which="minor", bottom=False, left=False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for i in range(len(rows)):
        for j in range(len(cols)):
            rgba = cmap(norm(array[i, j]))
            luminance = 0.2126 * rgba[0] + 0.7152 * rgba[1] + 0.0722 * rgba[2]
            ax.text(j, i, formatter(array[i, j]), ha="center", va="center",
                    fontsize=text_size, color="white" if luminance < 0.52 else "#172534")
    return image


def enrich_matrix(df, tail, index, columns, row_order, col_order):
    return df[df.target.eq(tail)].pivot(index=index, columns=columns, values="enrichment_fold").loc[row_order, col_order]


def export_figure(fig, folder, stem, dpi):
    fig.savefig(folder / (stem + ".pdf"), facecolor="white")
    fig.savefig(folder / (stem + ".png"), dpi=dpi, facecolor="white")
    plt.close(fig)


def set_plot_style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10.5,
        "axes.labelsize": 9, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#71808A",
        "axes.linewidth": 0.7, "text.color": "#253343", "axes.labelcolor": "#253343",
        "pdf.fonttype": 42, "savefig.facecolor": "white",
    })


def enrich_norm(*frames):
    values = pd.concat([f.enrichment_fold for f in frames])
    return Normalize(vmin=min(1.0, math.floor(values.min() * 2) / 2),
                     vmax=max(4.0, math.ceil(values.max() * 2) / 2))


def plot_primary(primary, folder, dpi, norm):
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.1), layout="constrained")
    for ax, tail, cmap in zip(axes, TAILS, [TOP_CMAP, BOTTOM_CMAP]):
        data = enrich_matrix(primary, tail, "env", "selection_pct", ENVS, PCTS)
        heat = annotated_heatmap(ax, data, ENVS, [f"{p}%" for p in PCTS], cmap, norm, lambda v: f"{v:.2f}")
        ax.set_title(f"{tail} selection", loc="left")
        ax.set_xlabel("Selection proportion")
        fig.colorbar(heat, ax=ax, shrink=0.80, label="Enrichment (×)")
    export_figure(fig, folder, "Figure5C_W1_positive_DTT", dpi)


def plot_full_figure5(primary, metrics, panel_path, folder, dpi, norm):
    fig = plt.figure(figsize=(9.2, 6.7), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[0.96, 1.12], wspace=0.10, hspace=0.12)
    a = fig.add_subplot(grid[0, 0])
    a.imshow(plt.imread(panel_path))
    a.axis("off")
    a.set_title("A   Web-based multi-trait ranking", loc="left", fontweight="bold")
    b = fig.add_subplot(grid[0, 1])
    data = metrics.pivot(index="trait", columns="env", values="PCC").loc[["EW", "PH", "DTT"], ENVS]
    heat = annotated_heatmap(b, data, ["EW", "PH", "DTT"], ENVS, PCC_CMAP, Normalize(0, 1),
                             lambda v: f"{v:.3f}", 9)
    b.set_title("B   Hybrid phenotype prediction", loc="left", fontweight="bold")
    b.set_xlabel("Environment")
    fig.colorbar(heat, ax=b, shrink=0.72, label="PCC")
    for j, (tail, cmap) in enumerate(zip(TAILS, [TOP_CMAP, BOTTOM_CMAP])):
        ax = fig.add_subplot(grid[1, j])
        data = enrich_matrix(primary, tail, "env", "selection_pct", ENVS, PCTS)
        heat = annotated_heatmap(ax, data, ENVS, [f"{p}%" for p in PCTS], cmap, norm,
                                 lambda v: f"{v:.2f}", 9)
        ax.set_title(("C   " if j == 0 else "     ") + f"{tail} selection (W1)", loc="left",
                     fontweight="bold" if j == 0 else "normal")
        ax.set_xlabel("Selection proportion")
        fig.colorbar(heat, ax=ax, shrink=0.80, label="Enrichment (×)")
    export_figure(fig, folder, "Figure5_revised", dpi)


def plot_overlap_curves(primary, folder, dpi):
    fig, axes = plt.subplots(2, 5, figsize=(9.2, 4.15), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.095, right=0.983, bottom=0.17, top=0.82, wspace=0.16, hspace=0.37)
    for i, tail in enumerate(TAILS):
        c = TOP_COLOR if tail == "Top" else BOTTOM_COLOR
        for j, env in enumerate(ENVS):
            ax = axes[i, j]
            df = primary[primary.env.eq(env) & primary.target.eq(tail)].sort_values("selection_pct")
            ax.plot(df.selection_pct, df.overlap_rate_pct, color=c, marker="o", markersize=3.4, lw=1.4)
            ax.plot(df.selection_pct, df.expected_random_overlap_rate_pct, color="#87939E",
                    linestyle="--", lw=1.0)
            ax.set_xticks([10, 14, 18, 20])
            ax.grid(axis="y", color="#E0E6EB", lw=0.6)
            if i == 0:
                ax.set_title(env, fontweight="bold")
                ax.tick_params(labelbottom=False)
            if j == 0:
                ax.set_ylabel(f"{tail}\noverlap (%)")
    maximum = max(primary.overlap_rate_pct.max(), primary.expected_random_overlap_rate_pct.max())
    axes[0, 0].set_ylim(0, 10 * math.ceil(maximum / 10))
    fig.supxlabel("Selection proportion (%)", fontsize=9, y=0.035)
    fig.legend([Line2D([0], [0], color=TOP_COLOR, marker="o", lw=1.4),
                Line2D([0], [0], color=BOTTOM_COLOR, marker="o", lw=1.4),
                Line2D([0], [0], color="#87939E", ls="--")],
               ["Top selection", "Bottom selection", "Uniform random expectation"], ncols=3,
               loc="upper center", bbox_to_anchor=(0.5, 0.98), frameon=False, fontsize=9)
    export_figure(fig, folder, "Supplemental_Figure_S3", dpi)


def plot_sensitivity(correlation, comparison, sensitivity, folder, dpi, norm):
    fig = plt.figure(figsize=(8.6, 5.8), layout="constrained")
    grid = fig.add_gridspec(2, 4, height_ratios=[1.03, 1.0], width_ratios=[1.0, 1.0, 1.0, 1.0])
    a = fig.add_subplot(grid[0, :2])
    # Equal or nearly equal rankings remain visible using a fixed -1 to 1 range.
    heat = annotated_heatmap(a, correlation.to_numpy(), list(SCENARIOS), list(SCENARIOS),
                             plt.get_cmap("RdBu"), Normalize(-1, 1), lambda v: f"{v:.3f}", 9.5)
    a.set_title("A   Rank correlation", loc="left", fontweight="bold")
    a.set_aspect("equal", adjustable="box")
    fig.colorbar(heat, ax=a, shrink=0.80, label="Spearman ρ")

    b = fig.add_subplot(grid[0, 2:])
    x = np.arange(len(comparison))
    width = 0.31
    for sign, tail, color in [(-1, "Top", TOP_COLOR), (1, "Bottom", BOTTOM_COLOR)]:
        values = comparison[f"{tail.lower()}_overlap_pct"]
        rects = b.bar(x + sign * width / 2, values, width=width, color=color, label=tail)
        b.bar_label(rects, labels=[f"{v:.1f}%" for v in values], padding=3, fontsize=8)
    b.set_ylim(0, 110)
    b.set_xticks(x, [f"{a} vs {b}" for a, b in zip(comparison.scenario_a, comparison.scenario_b)])
    b.set_ylabel("Candidate overlap (%)")
    b.grid(axis="y", color="#E0E6EB", lw=0.6)
    b.set_axisbelow(True)
    b.legend(frameon=False, ncols=2, loc="upper center", bbox_to_anchor=(0.5, 1.03), fontsize=8)
    b.set_title("B   Candidate-set agreement", loc="left", fontweight="bold")

    for j, (tail, cmap) in enumerate(zip(TAILS, [TOP_CMAP, BOTTOM_CMAP])):
        ax = fig.add_subplot(grid[1, j*2:j*2+2])
        data = enrich_matrix(sensitivity, tail, "scenario", "env", list(SCENARIOS), ENVS)
        labels = [f"{w} ({SCENARIO_LABELS[w]})" for w in SCENARIOS]
        heat = annotated_heatmap(ax, data, labels, ENVS, cmap, norm, lambda v: f"{v:.2f}", 9)
        ax.set_title(("C   " if j == 0 else "     ") + f"{tail} enrichment at 10%",
                     loc="left", fontweight="bold" if j == 0 else "normal")
        ax.set_xlabel("Environment")
        if j == 0:
            ax.set_ylabel("Scenario (DTT weight)")
        fig.colorbar(heat, ax=ax, shrink=0.8, label="Enrichment (×)")
    export_figure(fig, folder, "Supplemental_Figure_S4", dpi)


def make_summary(primary, sensitivity, comparisons, metrics, n, label_counts, args, archives_ok, web_ok):
    def summarise(frame):
        groups = frame.groupby("target", sort=False)
        return {tail: {"min_fold": float(g.enrichment_fold.min()),
                       "max_fold": float(g.enrichment_fold.max()),
                       "significant_q_lt_0_05": int(g.BH_q.lt(0.05).sum()),
                       "total": len(g)} for tail, g in groups}
    all_scenarios = {}
    for sid in SCENARIOS:
        f = sensitivity[sensitivity.scenario.eq(sid)]
        all_scenarios[sid] = {"tails": summarise(f), "max_q": float(f.BH_q.max()),
                              "n_q_lt_0_05": int(f.BH_q.lt(0.05).sum())}
    ew = metrics[metrics.trait.eq("EW")]
    return {
        "input_name": args.input.name, "input_sha256": sha256(args.input),
        "input_label_counts": label_counts, "N": n, "environment_order": ENVS,
        "weights_raw": {s: v.tolist() for s, v in SCENARIOS.items()}, "trait_order": TRAITS,
        "weights_abs_sum_normalized": {s: (v/np.abs(v).sum()).tolist() for s, v in SCENARIOS.items()},
        "primary": {"scenario": "W1", "pcts": PCTS, "tests": len(primary),
                    "tails": summarise(primary), "max_q": float(primary.BH_q.max()),
                    "n_q_lt_0_05": int(primary.BH_q.lt(.05).sum())},
        "sensitivity": {"pct": 10, "tests": len(sensitivity),
                        "n_q_lt_0_05": int(sensitivity.BH_q.lt(.05).sum()),
                        "max_q": float(sensitivity.BH_q.max()), "scenarios": all_scenarios},
        "pairwise": comparisons.to_dict(orient="records"),
        "EW_hybrid": {"RMSE_range_g": [float(ew.RMSE.min()), float(ew.RMSE.max())],
                      "bias_range_g": [float(ew.prediction_minus_observation_bias.min()),
                                       float(ew.prediction_minus_observation_bias.max())],
                      "predicted_mean_range_g": [float(ew.predicted_mean.min()), float(ew.predicted_mean.max())],
                      "observed_mean_range_g": [float(ew.observed_mean.min()), float(ew.observed_mean.max())],
                      "fraction_MSE_due_to_squared_bias_range": [float(ew.squared_bias_fraction_of_MSE.min()),
                                                                  float(ew.squared_bias_fraction_of_MSE.max())]},
        "archived_negative_direction_60_comparisons_reproduced": archives_ok,
        "web_display_reference_reproduced": web_ok,
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
                     "scipy": scipy.__version__, "matplotlib": matplotlib.__version__},
        "rounding": "half-up; top/bottom chosen with stable score-descending, hybrid-ID-ascending order",
        "population_reference": "All predicted hybrids; observed targets use three-trait complete cases per environment",
    }


def main():
    args = parse_args()
    tab = args.output / "tables"
    figs = args.output / "figures"
    for directory in (args.output, tab, figs):
        directory.mkdir(parents=True, exist_ok=True)
    predicted, observed, labels = load_data(args.input, args.prediction_label, args.observed_label, args.expected_n)
    means = predicted.groupby("hybrid", sort=True)[TRAITS].mean().reset_index()
    n = len(means)
    k = rounded_count(n, 10)
    normalized, params = normalize(means, "prediction_mean", "ALL_5_ENV")
    pred_rankings, obs_rankings, audit_rows = {}, {}, []
    ranks = normalized.copy()
    for scheme, weights in SCENARIOS.items():
        ranked = rank(normalized, weights)
        pred_rankings[scheme] = ranked
        ranked = ranked.assign(group_10pct=assign_groups(ranked, k))
        ranks = ranks.merge(ranked[["hybrid", "score", "rank", "group_10pct"]].rename(
            columns={c: f"{scheme}_{c}" for c in ["score", "rank", "group_10pct"]}),
            on="hybrid", validate="one_to_one")
    obs_long = []
    for env in ENVS:
        part = observed[observed.env.eq(env)]
        complete = part.dropna(subset=TRAITS)
        if len(complete) < 2:
            raise ValueError(f"Too few complete observations in {env}.")
        norm_obs, parameters = normalize(complete[["hybrid", *TRAITS]], "observation", env)
        params.extend(parameters)
        audit_rows.append({"env": env, "population_n": n,
                           "hybrids_with_any_record": len(part),
                           "complete_three_traits_n": len(complete),
                           "missing_or_incomplete_n": n - len(complete)})
        m = rounded_count(len(complete), 10)
        for scheme, weights in SCENARIOS.items():
            rank_obs = rank(norm_obs, weights)
            obs_rankings[(scheme, env)] = rank_obs
            obs_long.append(rank_obs.assign(env=env, scenario=scheme, group_10pct=assign_groups(rank_obs, m)))
    primary, _ = calculate_enrichment(pred_rankings, obs_rankings, ["W1"], PCTS, n)
    sensitivity, overlap_members = calculate_enrichment(pred_rankings, obs_rankings, list(SCENARIOS), [10], n, membership=True)
    assert len(primary) == 60 and len(sensitivity) == 30
    corr, comparison = candidate_comparisons(ranks, pred_rankings, n)
    metrics = hybrid_metrics(predicted, observed)
    archive_matches, web_matches = None, None
    if args.archived_negative_reference:
        archive = audit_archived(args.archived_negative_reference, pred_rankings, obs_rankings, n)
        save_table(archive, tab, "archived_negative_direction_check.tsv")
        archive_matches = True
    if args.web_score_reference:
        web = audit_web(args.web_score_reference, pred_rankings)
        save_table(web, tab, "web_display_score_check.tsv")
        web_matches = True
    weight_rows = []
    for s, weights in SCENARIOS.items():
        normalized_weights = weights / np.abs(weights).sum()
        for i, tr in enumerate(TRAITS):
            weight_rows.append({"scenario": s, "trait": tr, "raw_weight": weights[i],
                                "signed_normalized_weight": normalized_weights[i]})
    save_table(pd.DataFrame(weight_rows), tab, "selection_weights.tsv")
    save_table(means, tab, "predicted_five_environment_means.tsv")
    save_table(ranks, tab, "candidate_scores_ranks_and_groups.tsv")
    save_table(pd.concat(obs_long, ignore_index=True), tab, "observed_rankings_by_environment.tsv.gz")
    save_table(pd.DataFrame(params), tab, "minmax_parameters.tsv")
    save_table(pd.DataFrame(audit_rows), tab, "observation_completeness.tsv")
    save_table(corr, tab, "spearman_rank_correlation.tsv", index=True)
    save_table(comparison, tab, "pairwise_candidate_overlap_10pct.tsv")
    save_table(primary, tab, "W1_enrichment_10to20pct_60tests.tsv")
    save_table(sensitivity, tab, "DTT_sensitivity_enrichment_10pct_30tests.tsv")
    save_table(overlap_members, tab, "observed_predicted_overlap_members_10pct.tsv.gz")
    save_table(metrics, tab, "hybrid_prediction_metrics_and_bias.tsv")
    summary = make_summary(primary, sensitivity, comparison, metrics, n, labels, args,
                           archive_matches, web_matches)
    if args.parental_ew_cv:
        cv = pd.read_csv(args.parental_ew_cv, sep="\t")
        if set(cv.env) != set(ENVS) or cv.env.duplicated().any():
            raise ValueError("Parental EW cross-validation table must contain one row for each environment.")
        for col in ["parental_cv_PCC", "parental_cv_RMSE_g"]:
            cv[col] = pd.to_numeric(cv[col], errors="raise")
            if not np.isfinite(cv[col]).all():
                raise ValueError(f"Non-finite value in {col}")
        if (cv["parental_cv_RMSE_g"] <= 0).any():
            raise ValueError("Expected positive parental EW RMSE.")
        ew = metrics[metrics.trait.eq("EW")].drop(columns="trait").merge(cv, on="env", validate="one_to_one")
        ew["hybrid_to_parental_RMSE_ratio"] = ew["RMSE"] / ew["parental_cv_RMSE_g"]
        save_table(ew, tab, "EW_parental_cv_vs_hybrid_evaluation.tsv")
        summary["EW_parental_cv"] = {
            "input_name": args.parental_ew_cv.name,
            "input_sha256": sha256(args.parental_ew_cv),
            "RMSE_range_g": [float(cv.parental_cv_RMSE_g.min()), float(cv.parental_cv_RMSE_g.max())],
            "evaluation_scope": "Fold-mean summaries from Supplemental Table S7; descriptive comparison with the distinct F1 population."
        }
    (args.output / "analysis_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False,
                                                                    allow_nan=False) + "\n", encoding="utf-8")
    set_plot_style()
    norm = enrich_norm(primary, sensitivity)
    plot_primary(primary, figs, args.dpi, norm)
    if args.web_panel:
        plot_full_figure5(primary, metrics, args.web_panel, figs, args.dpi, norm)
    plot_overlap_curves(primary, figs, args.dpi)
    plot_sensitivity(corr, comparison, sensitivity, figs, args.dpi, norm)
    print(f"Validated {n:,} predictions in each of {len(ENVS)} environments.")
    print(f"W1 primary: {summary['primary']['n_q_lt_0_05']}/60 comparisons at BH q < 0.05.")
    print(f"Sensitivity: {summary['sensitivity']['n_q_lt_0_05']}/30 comparisons at BH q < 0.05.")
    print(comparison.to_string(index=False))
    print(f"Tables: {tab}; figures: {figs}")


if __name__ == "__main__":
    main()
