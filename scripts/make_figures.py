#!/usr/bin/env python3
"""Print the coordinates of the bars of Figures 12-14 in the paper (pgfplots) from results/*.csv.

    py scripts/make_figures.py

Every value is a median read directly from the CSV; the script changes no number.
A configuration that has not been measured is printed as "no data" instead of being filled in.
"""
import csv
from pathlib import Path

RES = Path(__file__).resolve().parent.parent / "results"
SETS = [(32, 9, 3), (64, 15, 10), (128, 31, 17)]
LABEL = "ABC"


def load(name):
    out = {}
    with open(RES / name, newline="") as f:
        for r in csv.DictReader(f):
            med = r.get("median_us") or r.get("median")
            out[(r["scheme"], int(r["n"]), int(r["t"]), int(r["a"]), r["metric"])] = float(med)
    return out


OPS, E2E = load("ops.csv"), load("e2e.csv")
if (RES / "e2e_large.csv").exists():
    E2E.update(load("e2e_large.csv"))  # (64,15,10) and (128,31,17), mode e2e_large


def series(name, scheme, metric, src=OPS, scale=1.0, dec=1):
    pts = []
    for lab, (n, t, a) in zip(LABEL, SETS):
        k = (scheme, n, t, a, metric)
        if k in src:
            pts.append(f"({lab},{src[k] * scale:.{dec}f})")
    print(f"  {name:<28} " + (" ".join(pts) if pts else "no data"))


def ab(p):
    return p[2] * (p[0] - 2 * p[1])


print("Figure 12(a): member, us per signature")
series("MBTS", "mbts", "sign_member_per_sig")
series("Non-blind baseline", "sprint", "sign_member_per_sig")
series("Snowblind", "snowblind", "sign_member_per_sig")
series("BLS", "bls", "sign_member_per_sig")
print("Figure 12(b): combiner, us per signature")
series("MBTS", "mbts", "sign_combine_per_sig")
series("Non-blind baseline", "sprint", "sign_combine_per_sig")
series("BLS", "bls", "sign_combine_per_sig")
print("Verification table, us")
series("MBTS", "mbts", "verify", dec=0)
series("Non-blind baseline", "sprint", "verify", dec=0)
series("BLS", "bls", "verify", dec=0)

print("Figure 13: preprocessing, ms per slot")
for name, scheme, metric in [("MBTS, all n", "mbts", "pre_total_of_medians"),
                             ("Non-blind baseline", "sprint_opt", "pre_total_of_medians"),
                             ("MBTS, t silent", "mbts", "pre_total_t_silent")]:
    pts = []
    for lab, p in zip(LABEL, SETS):
        k = (scheme, *p, metric)
        if k in OPS:
            pts.append(f"({lab},{OPS[k] / 1000 / ab(p):.2f})")
    print(f"  {name:<28} " + " ".join(pts))

print("Figure 14: end-to-end throughput (signatures/s), only configurations that finished")
for scheme in ["mbts", "sprint_opt", "snowblind", "bls"]:
    for p in SETS:
        k = (scheme, *p, "e2e_throughput_sig_per_s")
        if k in E2E:
            print(f"  {scheme:<12} {p}: {E2E[k]:.1f}")
missing = [p for p in SETS if ("mbts", *p, "e2e_throughput_sig_per_s") not in E2E]
if missing:
    print("  NO e2e FOR:", missing, "- re-run: cargo run --release --bin mbts_eval -- e2e_large results/e2e_large.csv")
