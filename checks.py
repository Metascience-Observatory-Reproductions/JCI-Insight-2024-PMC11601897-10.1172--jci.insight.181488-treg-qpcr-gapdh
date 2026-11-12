#!/usr/bin/env python3
"""Internal consistency checks for JCI Insight 2024;9(22):e181488 (PMC11601897).

Reads only the transcribed CSV files in this repository (`fig4g_qpcr.csv` and
`supplemental_table5_pvalues.csv`) and uses NumPy + SciPy.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
QPCR_CSV = HERE / "fig4g_qpcr.csv"
PVAL_CSV = HERE / "supplemental_table5_pvalues.csv"

SHEETS = [
    "Fig. 4G_TGFB1",
    "Fig. 4G_CTLA4",
    "Fig. 4G_KLRC1",
    "Fig. 4G_FGFBP2",
]


def load_qpcr():
    by_sheet = {s: [] for s in SHEETS}
    with QPCR_CSV.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            by_sheet[row["Sheet"]].append(row)
    return by_sheet


def load_pvals():
    by_sheet = {}
    with PVAL_CSV.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            by_sheet.setdefault(row["Sheet"], []).append(row)
    return by_sheet


def r_runif(seed: int, n: int) -> np.ndarray:
    """Bit-identical reproduction of R's `set.seed(seed); runif(n)` in pure NumPy."""
    s = np.uint32(seed)
    for _ in range(51):
        s = np.uint32(np.uint64(69069) * s + 1)
    mt = np.empty(624, dtype=np.uint32)
    for j in range(624):
        s = np.uint32(np.uint64(69069) * s + 1)
        mt[j] = s
    rs = np.random.RandomState()
    rs.set_state(("MT19937", mt, 624))
    y = rs.randint(0, 2**32, size=n, dtype=np.uint32)
    return y.astype(np.float64) * (2.0 ** -32)


def group_Labels(sheet_rows):
    """Extract the 36 (Sample Name, condition) group labels in sheet order."""
    labels = []
    cur_cond = ""
    for g in range(36):
        r0 = sheet_rows[g * 9]
        if r0["Sample Name"]:
            cur_cond = r0["Sample Name"]
        trt = r0["condition"]
        labels.append((cur_cond, trt))
    return labels


def to_pval_group_name(cond: str, trt: str) -> str:
    c = (
        cond.replace("H-", "Healthy-")
        .replace("YY1down", "YY1 shRNA")
        .replace("YY1up", "YY1")
    )
    t = trt.replace("TNFa", "TNFA").replace("IFNr", "IFNG")
    return f"{c}_{t}"


def main() -> None:
    qpcr = load_qpcr()
    pvals = load_pvals()

    # ------------------------------------------------------------------
    # 1. Identical CT blocks in Fig. 4G_FGFBP2
    # ------------------------------------------------------------------
    print("1. Identical 9-row CT blocks in Fig. 4G_FGFBP2:")
    fgf_rows = qpcr["Fig. 4G_FGFBP2"]
    fgf_labels = group_Labels(fgf_rows)
    ct_fgf = np.array([float(r["CT"]) for r in fgf_rows])
    gapdh_fgf = np.array([float(r["GAPDH"]) for r in fgf_rows])
    norm_fgf = np.array(
        [float(fgf_rows[k * 3]["normolize(2^-△△Ct)"]) for k in range(108)]
    )

    dup_groups = [30, 32, 35]
    base_ct = ct_fgf[dup_groups[0] * 9 : (dup_groups[0] + 1) * 9]
    for g in dup_groups:
        g_ct = ct_fgf[g * 9 : (g + 1) * 9]
        g_gapdh = gapdh_fgf[g * 9 : (g + 1) * 9]
        g_norm = norm_fgf[g * 3 : (g + 1) * 3]
        excel_start = int(fgf_rows[g * 9]["Row"])
        excel_end = int(fgf_rows[g * 9 + 8]["Row"])
        cond, trt = fgf_labels[g]
        assert np.array_equal(g_ct, base_ct)
        print(
            f"   Group {g:2d} ({cond}, {trt}; rows {excel_start}-{excel_end}): "
            f"CT = {g_ct.tolist()} (mean {g_ct.mean():.3f}), "
            f"GAPDH mean = {g_gapdh.mean():.3f}, "
            f"normolize(2^-△△Ct) = {[round(x, 2) for x in g_norm]} "
            f"(mean {g_norm.mean():.2f}, SD {g_norm.std(ddof=1):.2f})"
        )

    fgf_pval_map = {
        (r["group1"], r["group2"]): float(r["p"])
        for r in pvals["pvalue of FGFBP2"]
    }
    for i_idx in range(len(dup_groups)):
        for j_idx in range(i_idx + 1, len(dup_groups)):
            g1, g2 = dup_groups[i_idx], dup_groups[j_idx]
            n1 = to_pval_group_name(*fgf_labels[g1])
            n2 = to_pval_group_name(*fgf_labels[g2])
            p_pub = fgf_pval_map[(n1, n2)]
            print(f"   Supplemental Table 5 p ({n1} vs {n2}): {p_pub:.15g}")

    # ------------------------------------------------------------------
    # 2. Supplemental Table 5 p-values: Welch t-test and KLRC1 copy
    # ------------------------------------------------------------------
    print("\n2. Supplemental Table 5 (2,520 pairwise comparisons across 4 sheets):")
    sheet_pairs = [
        ("Fig. 4G_TGFB1", "pvalue of TGFB1"),
        ("Fig. 4G_CTLA4", "pvalue of CTLA4"),
        ("Fig. 4G_KLRC1", "pvalue of KLRC1"),
        ("Fig. 4G_FGFBP2", "pvalue of FGFBP2"),
    ]
    for q_sheet, p_sheet in sheet_pairs:
        s_rows = qpcr[q_sheet]
        labels = group_Labels(s_rows)
        name_to_vals = {}
        for g in range(36):
            gname = to_pval_group_name(*labels[g])
            vals = np.array(
                [float(s_rows[(g * 3 + s) * 3]["normolize(2^-△△Ct)"]) for s in range(3)]
            )
            name_to_vals[gname] = vals

        p_rows = pvals[p_sheet]
        diffs = []
        y_vals = set()
        for r in p_rows:
            y_vals.add(r[".y."])
            v1 = name_to_vals[r["group1"]]
            v2 = name_to_vals[r["group2"]]
            p_welch = float(stats.ttest_ind(v1, v2, equal_var=False).pvalue)
            p_pub = float(r["p"])
            diffs.append(abs(p_pub - p_welch))
        diffs_arr = np.array(diffs)
        n_match = int(np.sum(diffs_arr < 1e-5))
        print(
            f"   {p_sheet:16s} (.y.={sorted(y_vals)}): "
            f"{n_match}/{len(p_rows)} match Welch t-test within 1e-5 "
            f"(max |diff| = {diffs_arr.max():.2e})"
        )

    tgf_p = np.array([float(r["p"]) for r in pvals["pvalue of TGFB1"]])
    klr_p = np.array([float(r["p"]) for r in pvals["pvalue of KLRC1"]])
    tgf_fmt = np.array(
        [round(x, 9) if x >= 1e-4 else float(f"{x:.2e}") for x in tgf_p]
    )
    n_exact_9dp = int(np.sum(klr_p == np.round(tgf_p, 9)))
    n_exact_fmt = int(np.sum(klr_p == tgf_fmt))
    print(
        f"   pvalue of KLRC1 vs pvalue of TGFB1: "
        f"{n_exact_fmt}/630 exact matches ({n_exact_9dp} at round(p, 9) for p >= 1e-4, "
        f"{n_exact_fmt - n_exact_9dp} at 3 sig figs for p < 1e-4; max |diff| from unrounded TGFB1 = {np.max(np.abs(klr_p - tgf_p)):.2e})"
    )

    # ------------------------------------------------------------------
    # 3. Technical replicate vs biological sample variance (ANOVA)
    # ------------------------------------------------------------------
    print("\n3. Technical-replicate (3 rows/sample) vs biological-sample clustering:")
    gapdh = np.array([float(r["GAPDH"]) for r in qpcr["Fig. 4G_TGFB1"]])
    triplets = gapdh.reshape(108, 3)
    within_sds = triplets.std(axis=1, ddof=1)
    sample_means = triplets.mean(axis=1)
    f_all, p_all = stats.f_oneway(*triplets)
    print(
        f"   GAPDH across 108 3-row samples: within-sample SD mean = {within_sds.mean():.3f} "
        f"(median {np.median(within_sds):.3f}, range {within_sds.min():.3f}-{within_sds.max():.3f}), "
        f"between-sample-mean SD = {sample_means.std(ddof=1):.3f}, "
        f"one-way ANOVA F(107, 216) = {f_all:.3f}, p = {p_all:.3f}"
    )

    for sname in SHEETS:
        ct = np.array([float(r["CT"]) for r in qpcr[sname]])
        ss_between = 0.0
        ss_within = 0.0
        for g in range(36):
            block = ct[g * 9 : (g + 1) * 9].reshape(3, 3)
            g_mean = block.mean()
            s_means = block.mean(axis=1)
            ss_between += 3.0 * float(np.sum((s_means - g_mean) ** 2))
            ss_within += float(np.sum((block - s_means[:, None]) ** 2))
        df_b = 36 * 2
        df_w = 36 * 6
        f_val = (ss_between / df_b) / (ss_within / df_w)
        p_val = float(stats.f.sf(f_val, df_b, df_w))
        print(
            f"   {sname:14s} CT nested within-group sample ANOVA: "
            f"F({df_b}, {df_w}) = {f_val:.3f}, p = {p_val:.3f}"
        )

    # ------------------------------------------------------------------
    # 4. Parameter bounds and preceding 324 draws of set.seed(123)
    # ------------------------------------------------------------------
    print("\n4. R set.seed(123) stream properties:")
    u = r_runif(123, 648)
    u_block1 = u[:324]
    u_block2 = u[324:648]
    # Bounds on lo when width is fixed at 2.3, and linear bounds on (lo, hi)
    lo_at_23_min = float(np.max(gapdh - 0.0005 - 2.3 * u_block2))
    lo_at_23_max = float(np.min(gapdh + 0.0005 - 2.3 * u_block2))
    # Also check the minimum of round(26.7 + 2.3 * u[:324], 3)
    sim_block1 = np.round(26.7 + 2.3 * u_block1, 3)
    min_idx = int(np.argmin(u_block1))
    print(
        f"   Draws 324..647 with width 2.3: lo in [{lo_at_23_min:.6f}, {lo_at_23_max:.6f}] "
        f"(unique 3-decimal value: 26.701, giving hi = 29.001)"
    )
    print(
        f"   Draws 0..323 mapped by round(26.7 + 2.3 * u[0:324], 3): "
        f"min = {sim_block1.min():.3f} at 0-indexed draw {min_idx} "
        f"(u[{min_idx}] = {u_block1[min_idx]:.8f}, unrounded = {26.7 + 2.3 * u_block1[min_idx]:.6f}), "
        f"max = {sim_block1.max():.3f}"
    )
    gapdh_unrounded = 26.701 + 2.3 * u_block2
    gapdh_rounded = np.round(gapdh_unrounded, 3)
    max_unrounded_res = float(np.max(np.abs(gapdh - gapdh_unrounded)))
    ct_tgf = np.array([float(r["CT"]) for r in qpcr["Fig. 4G_TGFB1"]])
    dct_tgf = np.array([float(r["△Ct"]) for r in qpcr["Fig. 4G_TGFB1"]])
    print(
        f"   GAPDH max unrounded residual |published - raw|: {max_unrounded_res:.2e}; "
        f"△Ct max |diff| using rounded GAPDH = {np.max(np.abs(dct_tgf - (ct_tgf - gapdh_rounded))):.2e}, "
        f"using unrounded GAPDH = {np.max(np.abs(dct_tgf - (ct_tgf - gapdh_unrounded))):.2e}"
    )


if __name__ == "__main__":
    main()
