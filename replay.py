"""Regenerate the Fig. 4G qRT-PCR GAPDH and derived columns in PMC11601897 from R's set.seed(123).

Paper: Liu Z., Ke S.-R., Shi Z.-X., et al., "Dynamic transition of Tregs to cytotoxic phenotype
amid systemic inflammation in Graves' ophthalmopathy", JCI Insight 2024; 9(22): e181488.
https://doi.org/10.1172/jci.insight.181488

In the Supporting Data Values workbook (jciinsight-9-181488-s147.xlsx, transcribed in
fig4g_qpcr.csv), four sheets report the qRT-PCR data underlying Figure 4G:
  - Fig. 4G_TGFB1  (324 rows)
  - Fig. 4G_CTLA4  (324 rows)
  - Fig. 4G_KLRC1  (324 rows)
  - Fig. 4G_FGFBP2 (324 rows)

In all four sheets:
  1. All 324 cells of the 'GAPDH' reference Ct column (cells E3:E326, 4 x 324 = 1,296 cells)
     equal round(runif(324, 26.701, 29.001), 3) drawn from R's default Mersenne-Twister after
     set.seed(123) and 324 earlier uniform draws (stream positions 324..647).
  2. All five downstream columns in each sheet (4 x 756 = 3,024 cells) follow from the sheet's
     'CT' column and the rounded 3-decimal 'GAPDH' column to IEEE-754 double precision:
       - '△Ct'                = CT - GAPDH                                    (324 cells/sheet)
       - '△Ctmean'            = mean of each 3-row biological sample triplet  (108 cells/sheet)
       - '△△Ct'               = △Ctmean - mean(△Ctmean[ref_group])            (108 cells/sheet)
       - '2^-△△Ct'            = 2 ** (-△△Ct)                                  (108 cells/sheet)
       - 'normolize(2^-△△Ct)' = (2^-△△Ct) / mean(2^-△△Ct[ref_group])          (108 cells/sheet)
     where ref_group is the last group (Group 35: GO-YY1up, IFNr+TSHR, rows 318-326) for TGFB1
     and CTLA4, and the first group (Group 0: H-control, vehicle, rows 3-11) for KLRC1 and FGFBP2.

R's default RNG ("Mersenne-Twister") uses the same MT19937 twist and temper as NumPy's legacy
RandomState, differing only in seed scrambling (51 pre-steps + 624 state words via the linear
congruential step s <- (69069 * s + 1) mod 2^32, with mti = 624) and in converting each 32-bit
output y to a double in [0, 1) via y * 2^-32. `r_runif` below implements this in pure NumPy.

Run:  python replay.py      (needs only numpy; exits non-zero if any cell fails to reproduce)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SHEETS = ["Fig. 4G_TGFB1", "Fig. 4G_CTLA4", "Fig. 4G_KLRC1", "Fig. 4G_FGFBP2"]
REF_GROUP = {
    "Fig. 4G_TGFB1": 35,   # GO-YY1up, IFNr+TSHR (triplets 105..107, Excel rows 318..326)
    "Fig. 4G_CTLA4": 35,   # GO-YY1up, IFNr+TSHR (triplets 105..107, Excel rows 318..326)
    "Fig. 4G_KLRC1": 0,    # H-control, vehicle  (triplets 0..2,     Excel rows 3..11)
    "Fig. 4G_FGFBP2": 0,   # H-control, vehicle  (triplets 0..2,     Excel rows 3..11)
}
DERIVED_COLS = ["△Ct", "△Ctmean", "△△Ct", "2^-△△Ct", "normolize(2^-△△Ct)"]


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


def fmt_diff(d: float) -> str:
    return "0" if d == 0.0 else f"{d:.2e}"


def main() -> int:
    # --- 1. Generate the R set.seed(123) stream ---------------------------------------------
    u = r_runif(123, 648)
    # Draws 0..323: 324 earlier draws (note: min(round(26.7 + 2.3 * u[:324], 3)) == 26.701)
    # Draws 324..647: runif(324, 26.701, 29.001)
    gapdh_raw = 26.701 + (29.001 - 26.701) * u[324:648]
    gapdh_r3 = np.round(gapdh_raw, 3)

    # --- 2. Load the transcribed Fig. 4G sheets and compare every cell ----------------------
    rows = list(csv.DictReader(open(HERE / "fig4g_qpcr.csv", encoding="utf-8")))
    by_sheet = {s: [r for r in rows if r["Sheet"] == s] for s in SHEETS}

    out = []
    tally = {col: [0, 0] for col in ["GAPDH"] + DERIVED_COLS}
    sheet_tally = {s: [0, 0] for s in SHEETS}

    for s in SHEETS:
        srows = by_sheet[s]
        assert len(srows) == 324, f"{s}: expected 324 rows, got {len(srows)}"
        ct = np.array([float(r["CT"]) for r in srows], dtype=np.float64)

        # Recompute the 5 derived columns from CT and the rounded 3-decimal generated GAPDH
        dct = ct - gapdh_r3
        dct_mean = np.array([np.mean(dct[3 * k : 3 * k + 3]) for k in range(108)], dtype=np.float64)
        rg = REF_GROUP[s]
        ref_dct = np.mean(dct[rg * 9 : (rg + 1) * 9])
        ddct = dct_mean - ref_dct
        two_ddct = 2.0 ** (-ddct)
        ref_two = np.mean(two_ddct[rg * 3 : (rg + 1) * 3])
        norm_two = two_ddct / ref_two

        for i, r in enumerate(srows):
            crow = {
                "Sheet": r["Sheet"],
                "Row": r["Row"],
                "Sample Name": r["Sample Name"],
                "condition": r["condition"],
                "Target Name": r["Target Name"],
            }

            # GAPDH (compared at 3 printed decimals; exact unrounded output stored in compare.csv)
            pub_g = float(r["GAPDH"])
            ok_g = abs(pub_g - float(gapdh_r3[i])) == 0.0
            tally["GAPDH"][0] += int(ok_g)
            tally["GAPDH"][1] += 1
            sheet_tally[s][0] += int(ok_g)
            sheet_tally[s][1] += 1
            crow["GAPDH_published"] = r["GAPDH"]
            crow["GAPDH_generated"] = repr(float(gapdh_raw[i]))
            crow["GAPDH_diff"] = fmt_diff(pub_g - float(gapdh_raw[i]))

            # △Ct (every row)
            pub_dct = float(r["△Ct"])
            gen_dct = float(dct[i])
            ok_dct = abs(pub_dct - gen_dct) < 1e-12
            tally["△Ct"][0] += int(ok_dct)
            tally["△Ct"][1] += 1
            sheet_tally[s][0] += int(ok_dct)
            sheet_tally[s][1] += 1
            crow["△Ct_published"] = r["△Ct"]
            crow["△Ct_generated"] = repr(gen_dct)
            crow["△Ct_diff"] = fmt_diff(pub_dct - gen_dct)

            # Triplet-level derived columns (populated on the first row of each 3-row sample)
            if i % 3 == 0:
                k = i // 3
                trip_vals = [
                    ("△Ctmean", float(dct_mean[k])),
                    ("△△Ct", float(ddct[k])),
                    ("2^-△△Ct", float(two_ddct[k])),
                    ("normolize(2^-△△Ct)", float(norm_two[k])),
                ]
                for col, gval in trip_vals:
                    pval = float(r[col])
                    ok_c = abs(pval - gval) < 1e-12
                    tally[col][0] += int(ok_c)
                    tally[col][1] += 1
                    sheet_tally[s][0] += int(ok_c)
                    sheet_tally[s][1] += 1
                    crow[f"{col}_published"] = r[col]
                    crow[f"{col}_generated"] = repr(gval)
                    crow[f"{col}_diff"] = fmt_diff(pval - gval)
            else:
                for col in ["△Ctmean", "△△Ct", "2^-△△Ct", "normolize(2^-△△Ct)"]:
                    crow[f"{col}_published"] = ""
                    crow[f"{col}_generated"] = ""
                    crow[f"{col}_diff"] = ""

            out.append(crow)

    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)

    for s in SHEETS:
        ok_s, n_s = sheet_tally[s]
        print(f"{s:<16}: {ok_s:4d} of {n_s:4d} cells reproduced (324 GAPDH + 756 derived)")
    print("-" * 74)
    for col, (ok_c, n_c) in tally.items():
        print(f"Column {col:<20}: {ok_c:4d} of {n_c:4d} cells reproduced across 4 sheets")

    total_ok = sum(v[0] for v in tally.values())
    total_n = sum(v[1] for v in tally.values())
    print(
        f"\n{total_ok} of {total_n} published cells reproduced "
        f"({tally['GAPDH'][0]} of {tally['GAPDH'][1]} GAPDH cells at 3 decimals, "
        f"{total_ok - tally['GAPDH'][0]} of {total_n - tally['GAPDH'][1]} derived cells)."
    )
    return 0 if total_ok == total_n else 1


if __name__ == "__main__":
    sys.exit(main())
