"""Consistency checks for PMC12314028 that need no generator beyond R's set.seed(0) stream (from replay.py).

Run:  python checks.py   (numpy and scipy)
Reads the transcribed CSVs in this folder. Prints numbered observations that the README cites.
"""
import csv
from pathlib import Path

import numpy as np
from scipy import stats

import replay                                # r_rnorm, r_unif: R's streams in NumPy

HERE = Path(__file__).resolve().parent


def table(name):
    rows = list(csv.DictReader(open(HERE / name, encoding="utf-8")))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


CK = table("PMC12314028-proglacial-soil-tp-tn.csv")
NAT = table("natural_soil.csv")
SHEETS = {"CK treatment": CK, "Natural soil": NAT, "N addition treatment": table("n_addition.csv"),
          "P addition treatment": table("p_addition.csv"), "combined N and P addition": table("n_p_addition.csv")}
PROP = table("soil_property_data.csv")
STAT = list(csv.DictReader(open(HERE / "statistical_parameters.csv", encoding="utf-8")))
Z = replay.r_rnorm(0, 300000)                # R: set.seed(0); rnorm(300000)
U = replay.r_unif(0, 300000)                 # R: set.seed(0); runif(300000)


def window_corr(stream, y):
    """Pearson r of y with every window of len(y) consecutive draws (FFT)."""
    n, N = len(y), len(stream)
    m = N - n + 1
    y = y - y.mean()
    L = 1 << int(np.ceil(np.log2(N + n)))
    cc = np.fft.irfft(np.fft.rfft(stream, L) * np.conj(np.fft.rfft(y, L)), L)[:m]
    cs, cs2 = np.r_[0, np.cumsum(stream)], np.r_[0, np.cumsum(stream * stream)]
    mean = (cs[n:n + m] - cs[:m]) / n
    var = (cs2[n:n + m] - cs2[:m]) / n - mean ** 2
    return cc / n / np.sqrt(var) / y.std()


print("1. Table 1 against the two 90-row sheets (mean +/- SD of the sheet columns, 2 decimals)")
TABLE1 = {"pH": (8.43, 0.17), "TOC": (2.11, 0.60), "TN": (0.09, 0.02), "TP": (1.38, 0.08)}
for col, (m, s) in TABLE1.items():
    row = []
    for sheet in ("CK treatment", "Natural soil"):
        v = SHEETS[sheet][col]
        row.append(f"{sheet}: {v.mean():.2f} +/- {v.std(ddof=1):.2f} "
                   f"({'matches' if (round(v.mean(), 2), round(v.std(ddof=1), 2)) == (m, s) else 'differs'})")
    print(f"   {col:3s} Table 1 {m} +/- {s}   " + "   ".join(row))
T1_PROP = {"Fe": (30.87, 3.09), "Al": (67.67, 3.27), "Soil moisture": (9.05, 0.16), "Soil temperature": (11.8, 1.4),
           "bulk density": (1.82, 0.12), "Coarse grains": (42.53, 3.02), "Fine grains": (45.04, 1.87),
           "Silt + clay": (12.42, 3.83)}
for col, (m, s) in T1_PROP.items():
    v = PROP[col]
    print(f"   {col:17s} Table 1 {m} +/- {s}   soil property data (n=10): {v.mean():.2f} +/- {v.std(ddof=1):.2f}")
print(f"   the 'soil property data' sheet has {len(PROP['Sample'])} rows, as the Table 1 footnote says for Fe, Al etc.")

print("\n2. 'Statistical parameters' sheet against the columns of each sheet (mean and SD, as printed)")
for sheet, cols in SHEETS.items():
    nm = nsd = nmean = nsdok = 0
    for r in STAT:
        t = r["treatment"].replace("The treatment with ", "")
        t = {"CK treatment": "CK treatment", "Natural soil": "Natural soil"}.get(t, t)
        if t != sheet and not (sheet == "combined N and P addition" and t == "combined N and P addition"):
            continue
        col = r["column"]
        if col not in cols or r["statistic"] == "Coefficient of variation":
            continue
        pub = float(r["value"])
        v = cols[col]
        calc = v.mean() if r["statistic"] == "Mean value" else v.std(ddof=1)
        dec = len(r["value"].split(".")[1]) if "." in r["value"] else 0
        ok = abs(round(calc, dec) - pub) < 1e-9
        if r["statistic"] == "Mean value":
            nmean += ok; nm += 1
        else:
            nsdok += ok; nsd += 1
    print(f"   {sheet:27s} means reproduced from the column {nmean} of {nm}; SDs {nsdok} of {nsd}")

print("\n3. Correlations between columns of the CK treatment sheet")
names = list(CK)
others = [c for c in names if c not in ("TP", "TN")]
pairs = [abs(np.corrcoef(CK[a], CK[b])[0, 1]) for i, a in enumerate(others) for b in others[i + 1:]]
print(f"   the other {len(others)} columns: {len(pairs)} pairs, median |r| = {np.median(pairs):.2f}, "
      f"min {min(pairs):.2f}, max {max(pairs):.2f}")
for c in ("TP", "TN"):
    r = [abs(np.corrcoef(CK[c], CK[o])[0, 1]) for o in others]
    print(f"   {c}: |r| with the {len(others)} other columns: median {np.median(r):.2f}, max {max(r):.2f}")
print(f"   TP vs TN: r = {np.corrcoef(CK['TP'], CK['TN'])[0, 1]:.2f}")

print("\n4. The regressions of Fig. 1 (CK sheet, n = 90): paper says p < 0.001 for AP-NH4 and AP-NOx, p > 0.05 for the rest")
for lab, x, y in (("A  AP ~ ammonium N", "ammonium N", "AP"), ("B  AP ~ NOx-N", "NOxˉ–N", "AP"),
                  ("C  AP ~ TP", "TP", "AP"), ("D  TN ~ ammonium N", "ammonium N", "TN"),
                  ("E  TN ~ NOx-N", "NOxˉ–N", "TN"), ("F  TN ~ TP", "TP", "TN")):
    r = stats.linregress(CK[x], CK[y])
    print(f"   Fig 1{lab:20s} r = {r.rvalue:+.3f}, p = {r.pvalue:.2g}")

print("\n5. Search of every 90-row column of the five treatment sheets against 300,000 draws of set.seed(0)")
print("   (best |r| over all windows of 90 consecutive draws; chance level is about 0.5)")
best = {}
for sheet, cols in SHEETS.items():
    for c, v in cols.items():
        rz, ru = window_corr(Z, v), window_corr(U, v)
        iz, iu = int(np.argmax(np.abs(rz))), int(np.argmax(np.abs(ru)))
        best[(sheet, c)] = (abs(rz[iz]), iz, abs(ru[iu]), iu, np.sort(np.abs(rz))[-2])
hi = sorted(best.items(), key=lambda kv: -kv[1][0])
for (sheet, c), (rz, iz, ru, iu, second) in hi[:4]:
    print(f"   {sheet} / {c}: rnorm window {iz} (= block {iz / 90:g}) |r| = {rz:.4f}; runif best |r| = {ru:.2f}")
rest = [(k, v) for k, v in hi if (k[0], k[1]) not in (("CK treatment", "TP"), ("CK treatment", "TN"),
                                                      ("Natural soil", "TP"), ("Natural soil", "TN"))]
print(f"   the other {len(rest)} columns: best |r| over rnorm windows {max(v[0] for _, v in rest):.2f}, "
      f"over runif windows {max(v[2] for _, v in rest):.2f}")
for (sheet, c) in (("CK treatment", "TP"), ("CK treatment", "TN")):
    rz, iz, ru, iu, second = best[(sheet, c)]
    print(f"   {sheet} {c}: best window {iz} |r| = {rz:.4f}; the next best window anywhere has |r| = {second:.2f}")

print("\n6. Natural soil TP and TN against the same stream blocks as the CK columns")
for c, off in (("TP", 4770), ("TN", 27090)):
    r = np.corrcoef(NAT[c], Z[off:off + 90])[0, 1]
    b, a = np.polyfit(Z[off:off + 90], NAT[c], 1)
    res = NAT[c] - (a + b * Z[off:off + 90])
    print(f"   Natural soil {c}: r with z[{off}:{off + 90}] = {r:.3f}; best straight-line fit leaves residuals up to "
          f"{np.abs(res).max():.3f} (printed step 0.001) -> not reproduced")
r = [np.corrcoef(CK[c], NAT[c])[0, 1] for c in names]
print(f"   row by row, Natural soil vs CK, all {len(names)} columns: r from {min(r):.2f} to {max(r):.2f}")

print("\n7. Feasible (mean, sd) for the two reproduced columns: round(mean + sd * z, 3) equal to all 90 printed values")
for col, off, a0, da in (("TP", 4770, 1.386, 1e-4), ("TN", 27090, 0.085, 1e-5)):
    w, v = Z[off:off + 90], CK[col]
    feas = []
    for a in a0 + da * np.arange(-400, 401) / 10:
        lo, hi_ = -np.inf, np.inf
        for vi, wi in zip(v, w):
            l, h = (vi - 0.0005 - a) / wi, (vi + 0.0005 - a) / wi
            lo, hi_ = max(lo, min(l, h)), min(hi_, max(l, h))
        if lo < hi_:
            feas.append((a, lo, hi_))
    if feas:
        print(f"   {col}: mean from {feas[0][0]:.6f} to {feas[-1][0]:.6f} (grid step {da / 10:g}); at mean {a0}: "
              f"sd {[f for f in feas if abs(f[0] - a0) < da / 20][0][1]:.5f} to {[f for f in feas if abs(f[0] - a0) < da / 20][0][2]:.5f}")
    else:
        print(f"   {col}: no feasible (mean, sd) on the grid")
    print(f"   {col}: sample mean of the printed values {v.mean():.4f}, SD {v.std(ddof=1):.4f}")
