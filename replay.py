"""Regenerate the TP and TN columns of the 'CK treatment' sheet of PMC12314028 from R's set.seed(0); rnorm(),
with NumPy only.

Paper: Sun H., Yu D., Zhou J., Chen Y., "Large-scale experimental evidence of carbon-mediated N and P
co-amplification in proglacial soils", Nature Communications 16 (2025). https://doi.org/10.1038/s41467-025-62425-2
Source data: 41467_2025_62425_MOESM4_ESM.xlsx, sheet 'CK treatment' (90 rows), transcribed in
PMC12314028-proglacial-soil-tp-tn.csv.

The stream is R's default generator: set.seed(0), then one long rnorm(). R scrambles the seed, loads the
Mersenne Twister, and turns each normal from two uniforms by inversion (norm.type "Inversion"). This script
does all of that itself (R's RNG.c, norm_rand.c and qnorm.c, algorithm AS 241); NumPy's raw MT19937 only
supplies the 32-bit words. z[k] below is the k-th rnorm() draw counting from 0 (R's rnorm(n)[k + 1]).

Recipe (value = round(mean + sd * z[p], 3), p = stream positions of the 90 rows, in row order):
  column   stream positions   mean    sd
  TP        4770 -  4859      1.386   0.07625
  TN       27090 - 27179      0.085   0.01536
Positions 4770 = 53 * 90 and 27090 = 301 * 90 are whole blocks of 90 draws. The draws before, between and
after the two blocks do not match any other column of the workbook (see README). The mean and sd are the
roundest values that reproduce all 90 printed values of a column; each interval of (mean, sd) that does so is
narrow but not a single point (TP: sd 0.07622-0.07629 at mean 1.386), so they are not claimed to be the authors'
numbers.

Run:  python replay.py   (needs only numpy; writes compare.csv; exits non-zero if any claimed cell differs)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED = 0
DECIMALS = 3
N_ROWS = 90

# column, first stream position, mean, sd
BLOCKS = [
    ("TP", 4770, 1.386, 0.07625),
    ("TN", 27090, 0.085, 0.01536),
]


def r_unif(seed, n):
    """R: set.seed(seed); runif(n) as floats (Mersenne Twister, R's own seed scrambling)."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):                                   # R: initial scrambling of the seed
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):                                  # R: 625 words, the first one is overwritten
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    bg = np.random.MT19937()
    bg.state = {"bit_generator": "MT19937",
                "state": {"key": np.array(words[1:], dtype=np.uint32), "pos": 624}}   # R: dummy[0] = 624
    raw = bg.random_raw(n).astype(np.float64)
    u = raw * 2.3283064365386963e-10                      # R: MT_genrand() = genrand * 2^-32
    return np.clip(u, 0.5 * 2.328306437080797e-10, 1 - 0.5 * 2.328306437080797e-10)   # R: fixup()


def qnorm(p):
    """R's qnorm(p), lower tail, mean 0, sd 1 (Wichura's AS 241), vectorised."""
    p = np.asarray(p, dtype=np.float64)
    q = p - 0.5
    out = np.empty_like(p)
    c = np.abs(q) <= 0.425
    r = 0.180625 - q[c] * q[c]
    out[c] = q[c] * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r
                         + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r
                      + 133.14166789178437745) * r + 3.387132872796366608) / (
        ((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r
            + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r
          + 42.313330701600911252) * r + 1.0)
    t = ~c
    r = np.where(q[t] < 0, p[t], 1.0 - p[t])
    r = np.sqrt(-np.log(r))
    val = np.empty_like(r)
    m = r <= 5.0
    a = r[m] - 1.6
    val[m] = (((((((a * 7.7454501427834140764e-4 + 0.0227238449892691845833) * a + 0.24178072517745061177) * a
                  + 1.27045825245236838258) * a + 3.64784832476320460504) * a + 5.7694972214606914055) * a
               + 4.6303378461565452959) * a + 1.42343711074968357734) / (
        ((((((a * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * a + 0.0151986665636164571966) * a
            + 0.14810397642748007459) * a + 0.68976733498510000455) * a + 1.6763848301838038494) * a
          + 2.05319162663775882187) * a + 1.0)
    a = r[~m] - 5.0
    val[~m] = (((((((a * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * a + 0.0012426609473880784386) * a
                   + 0.026532189526576123093) * a + 0.29656057182850489123) * a + 1.7848265399172913358) * a
                + 5.4637849111641143699) * a + 6.6579046435011037772) / (
        ((((((a * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * a + 1.8463183175100546818e-5) * a
            + 7.868691311456132591e-4) * a + 0.0148753612908506148525) * a + 0.13692988092273580531) * a
          + 0.59983220655588793769) * a + 1.0)
    val = np.where(q[t] < 0, -val, val)
    out[t] = val
    return out


def r_rnorm(seed, n):
    """R: set.seed(seed); rnorm(n)  (norm.type 'Inversion': two uniforms per normal, BIG = 2^27)."""
    big = 134217728.0
    u = r_unif(seed, 2 * n)
    u1, u2 = u[0::2], u[1::2]
    return qnorm((np.floor(big * u1) + u2) / big)


def main():
    z = r_rnorm(SEED, max(off for _, off, _, _ in BLOCKS) + N_ROWS)
    rows = list(csv.DictReader(open(HERE / "PMC12314028-proglacial-soil-tp-tn.csv", encoding="utf-8")))
    assert len(rows) == N_ROWS
    out = [{"row": i + 1} for i in range(N_ROWS)]
    ok = n = 0
    for col, off, mean, sd in BLOCKS:
        gen = mean + sd * z[off:off + N_ROWS]
        k = 0
        for i, r in enumerate(rows):
            g = float(gen[i])
            d = float(r[col]) - g
            k += abs(d) <= 0.5 * 10 ** -DECIMALS + 1e-9          # printed value = round(generated, 3)
            out[i][col + "_published"] = r[col]
            out[i][col + "_generated"] = repr(g)
            out[i][col + "_diff"] = "0" if d == 0 else f"{d:.2e}"
        print(f"{col}: {k} of {N_ROWS} values reproduced (stream positions {off}-{off + N_ROWS - 1}, "
              f"round({mean} + {sd} * z, {DECIMALS}))")
        ok += k
        n += N_ROWS
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(f"\n{ok} of {n} values reproduced (TP and TN of the CK treatment sheet; see README for the other columns).")
    return 0 if ok == n else 1


if __name__ == "__main__":
    sys.exit(main())
