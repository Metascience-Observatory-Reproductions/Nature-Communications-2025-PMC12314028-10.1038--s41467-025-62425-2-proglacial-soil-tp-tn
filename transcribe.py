"""Transcribe the source-data workbook of PMC12314028 into CSV files (needs openpyxl and
sources/41467_2025_62425_MOESM4_ESM.xlsx; the CSVs are committed, so replay.py and checks.py do not need it).

Paper: Sun H., Yu D., Zhou J., Chen Y., "Large-scale experimental evidence of carbon-mediated N and P
co-amplification in proglacial soils", Nature Communications 16 (2025). https://doi.org/10.1038/s41467-025-62425-2
Workbook: 41467_2025_62425_MOESM4_ESM.xlsx (the "Source Data file.xlsx" of the Data availability statement).

Writes, with the workbook's own column names (the units row is dropped; trailing spaces are stripped):
  PMC12314028-proglacial-soil-tp-tn.csv   sheet 'CK treatment' (90 rows x 15 columns)
  natural_soil.csv, n_addition.csv, p_addition.csv, n_p_addition.csv   the other 90-row sheets
  soil_property_data.csv                  sheet 'soil property data' (10 rows)
  statistical_parameters.csv              sheet 'Statistical parameters' in long form
"""
import csv
from pathlib import Path

import openpyxl

HERE = Path(__file__).resolve().parent
wb = openpyxl.load_workbook(HERE / "sources" / "41467_2025_62425_MOESM4_ESM.xlsx", data_only=True)


def clean(x):
    return x.strip() if isinstance(x, str) else x


def fmt(x):
    return "" if x is None else repr(x) if isinstance(x, float) else str(x)


def write(path, header, rows):
    with open(HERE / path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows([[fmt(v) for v in r] for r in rows])
    print(path, len(rows), "rows,", len(header), "columns")


for sheet, path in [("CK treatment", "PMC12314028-proglacial-soil-tp-tn.csv"), ("Natural soil", "natural_soil.csv"),
                    ("N addition treatment", "n_addition.csv"), ("P addition treatment", "p_addition.csv"),
                    ("combined N and P addition", "n_p_addition.csv")]:
    rows = list(wb[sheet].iter_rows(values_only=True))
    ncol = max(i for i, h in enumerate(rows[2]) if h is not None) + 1
    write(path, [clean(h) for h in rows[2][:ncol]], [r[:ncol] for r in rows[3:] if r[0] is not None])

rows = list(wb["soil property data"].iter_rows(values_only=True))
write("soil_property_data.csv", [clean(h) for h in rows[2]], [r for r in rows[3:] if r[0] is not None])

out, treatment = [], None
for r in wb["Statistical parameters"].iter_rows(values_only=True):
    if r[0] is None and r[1] and r[1] not in ("mg/kg",) and all(v is None for v in r[2:]):
        treatment = clean(r[1])
    elif r[0] == "Statistical parameters":
        names = [clean(h) for h in r[1:] if h is not None]
    elif r[0] in ("Mean value", "Standard deviation", "Coefficient of variation"):
        out += [(treatment, r[0], n, r[1 + j]) for j, n in enumerate(names)]
write("statistical_parameters.csv", ["treatment", "statistic", "column", "value"], out)
