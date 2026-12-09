#!/usr/bin/env python3
"""Generate the table rows and the figures quoted in the paper from results/*.csv.

    python scripts/make_tables.py                 # print to the screen
    python scripts/make_tables.py --patch X.tex   # overwrite the table bodies in X.tex
"""
import csv
import re
import sys
from pathlib import Path

RES = Path(__file__).resolve().parent.parent / "results"
SETS = [(32, 9, 3), (64, 15, 10), (128, 31, 17)]
SWEEP_A = [1, 2, 4, 8, 12, 16]


def load(name):
    out = {}
    with open(RES / name, newline="") as f:
        for r in csv.DictReader(f):
            key = (r["scheme"], int(r["n"]), int(r["t"]), int(r["a"]), r["metric"])
            med = r.get("median_us") or r.get("median")
            out[key] = (float(med), float(r["p95_us"] if "p95_us" in r else r["p95"]),
                        float(r["ci_lo"]), float(r["ci_hi"]), int(r["samples"]), int(r["b"]))
    return out


OPS = load("ops.csv")
E2E = load("e2e.csv")


def v(scheme, p, metric, d=OPS):
    return d[(scheme, *p, metric)][0]


def num(x, dec):
    return f"{x:.{dec}f}".replace(".", "{,}")


def cell(scheme, p, metric, scale=1.0, dec=0):
    med, p95, lo, hi, *_ = OPS[(scheme, *p, metric)]
    m, q, l, h = (num(x * scale, dec) for x in (med, p95, lo, hi))
    return f"{m} ({q}) [{l}; {h}]"


def ab(p):
    return p[2] * (p[0] - 2 * p[1])


def label(p):
    return f"$({p[0]},{p[1]},{p[2]})$"


def row(*cells):
    return " & ".join(cells) + r"\\"


def tab_sign():
    def line(name, scheme, metric, scale=1.0, dec=0):
        return row(name, *(cell(scheme, p, metric, scale, dec) for p in SETS))
    return [
        line(r"Requester: $\mathsf{Blind}$ ($\mu$s)", "mbts", "sign_request_per_sig"),
        line("Member: open (ms/row)", "mbts", "sign_open_per_row", 1e-3, 3),
        line("Member: respond (ms/row)", "mbts", "sign_respond_per_row", 1e-3, 2),
        line("Combine and unblind (ms/row)", "mbts", "sign_combine_per_row", 1e-3, 2),
        line(r"Verify one signature ($\mu$s)", "mbts", "verify"),
        r"\midrule",
        line(r"Baseline: respond ($\mu$s/row)", "sprint", "sign_respond_per_row", 1.0, 1),
        line("Baseline: combine (ms/row)", "sprint", "sign_combine_per_row", 1e-3, 2),
        line(r"Baseline: verify ($\mu$s)", "sprint", "verify"),
        line("Snowblind: one signer (ms/signature)", "snowblind", "sign_member_per_sig", 1e-3, 2),
        line("Blind BLS: one member (ms/signature)", "bls", "sign_member_per_sig", 1e-3, 2),
        line("Blind BLS: combine, unblind (ms/signature)", "bls", "sign_combine_per_sig", 1e-3, 2),
        line("Blind BLS: verify (ms)", "bls", "verify", 1e-3, 2),
    ]


def tab_pre():
    out = []
    for p in SETS:
        full = v("mbts", p, "pre_total_of_medians")
        out.append(row(label(p), str(ab(p)), num(full / 1e6, 3),
                       num(v("mbts", p, "pre_total_t_silent") / 1e6, 2),
                       num(v("sprint_opt", p, "pre_total_of_medians") / 1e6, 3),
                       num(v("sprint", p, "pre_total_of_medians") / 1e6, 3),
                       num(full / ab(p) / 1e3, 2)))
    return out


def tab_phase():
    names = [("Deal", "pre_deal"), ("Check dealt shares", "pre_check_dealings"),
             ("Digest and mix", "pre_mix_shares"),
             ("Publish points and proof", "pre_publish_points"),
             ("Batch-check point messages", "pre_verify_points"), ("Derive slots", "pre_derive_lot")]
    return [row(n, *(cell("mbts", p, m, 1e-3, 1) for p in SETS)) for n, m in names]


def amort(p):
    pre = v("mbts", p, "pre_total_of_medians") / ab(p) / 1e3
    sign = v("mbts", p, "sign_member_per_sig") / 1e3
    silent = v("mbts", p, "pre_total_t_silent") / ab(p) / 1e3 + sign
    sb = v("snowblind", p, "sign_member_per_sig") / 1e3
    shared = (p[1] + 1) / p[0] * sb
    return pre, sign, pre + sign, silent, sb, shared, p[0] * (pre + sign), (p[1] + 1) * sb


def tab_amort():
    out = []
    for p in SETS:
        a = amort(p)
        out.append(row(label(p), *(num(x, 2) for x in a[:6]), num(a[6], 0), num(a[7], 0)))
    return out


def tab_throughput():
    out = []
    schemes = (("mbts", r"\MHBTS{}"), ("sprint_opt", "Non-blind baseline"),
               ("snowblind", "Snowblind"), ("bls", "Threshold blind BLS"))
    for p in SETS:
        for scheme, name in schemes:
            batched = scheme in ("mbts", "sprint_opt")
            pre = num(v(scheme, p, "e2e_pre_s", E2E), 1) if batched else "--"
            on = num(v(scheme, p, "e2e_online_ms", E2E) / 1e3, 3) if batched else "--"
            tot = E2E[(scheme, *p, "e2e_total_s")]
            total = f"{num(tot[0], 1)} ({num(tot[1], 1)})" if batched else "--"
            thr = E2E[(scheme, *p, "e2e_throughput_sig_per_s")]
            out.append(row(label(p), name, pre, on, total, num(thr[0], 1),
                           f"[{num(thr[2], 1)}; {num(thr[3], 1)}]", str(thr[4])))
        if p != SETS[-1]:
            out.append(r"\midrule")
    return out


def tab_sweep():
    out = []
    for a in SWEEP_A:
        p = (64, 10, a)
        out.append(row(str(a), num(v("mbts", p, "sweep_pre_per_slot") / 1e3, 2),
                       num(v("sprint_opt", p, "sweep_pre_per_slot") / 1e3, 2),
                       num(v("mbts", p, "sweep_member_per_sig") / 1e3, 2),
                       num(v("snowblind", p, "sign_member_per_sig") / 1e3, 2),
                       num(v("mbts", p, "sweep_combine_per_sig") / 1e3, 2)))
    return out


def tab_bsprint():
    p = (1, 0, 1)
    names = [(r"$\mathsf{Commit}$ (signer)", "commit"), (r"$\mathsf{Blind}$ (requester)", "blind"),
             (r"$\mathsf{BResp}$ (signer)", "respond"), (r"$\mathsf{Unblind}$ (requester)", "unblind"),
             (r"$\mathsf{BVerify}$ (verifier)", "verify")]
    out = []
    for n, m in names:
        dec = 2 if m == "respond" else 0
        out.append(row(n, cell("bsprint", p, m, 1.0, dec)))
    return out


def tab_ssprint():
    sets = [(n, t, 1) for n, t, _ in SETS]

    def line(name, metric, scale, dec):
        return row(name, *(cell("ssprint", p, metric, scale, dec) for p in sets))
    return [
        line("Preprocessing, one member (ms/lot)", "pre_total", 1e-3, 1),
        row("The same, per slot (ms)",
            *(num(v("ssprint", p, "pre_per_slot") / 1e3, 2) for p in sets)),
        line(r"$\mathsf{Open}_i$ (ms)", "open", 1e-3, 3),
        line(r"$\mathsf{Respond}_i$ (ms)", "respond", 1e-3, 2),
        line(r"$\mathsf{Combine}$ and $\mathsf{Unblind}$ (ms)", "combine_unblind", 1e-3, 2),
        line(r"$\mathsf{Verify}$ ($\mu$s)", "verify", 1.0, 0),
    ]


TABLES = {
    "tab:bsprint": tab_bsprint, "tab:ssprint": tab_ssprint, "tab:sign": tab_sign,
    "tab:pre": tab_pre, "tab:phase": tab_phase, "tab:amort": tab_amort,
    "tab:throughput": tab_throughput, "tab:sweep": tab_sweep,
}


def facts():
    print("% ---- numbers quoted in the running text")
    for p in SETS:
        full = v("mbts", p, "pre_total_of_medians")
        sil = v("mbts", p, "pre_total_t_silent")
        opt = v("sprint_opt", p, "pre_total_of_medians")
        thr = {s: v(s, p, "e2e_throughput_sig_per_s", E2E) for s in ("mbts", "sprint_opt", "snowblind", "bls")}
        online = ab(p) / (v("mbts", p, "e2e_online_ms", E2E) / 1e3)
        a = amort(p)
        print(f"{p}: pre/opt={full/opt:.2f} silent/full={sil/full:.1f} thr={thr} "
              f"opt/mbts={thr['sprint_opt']/thr['mbts']:.2f} mbts/sb={thr['mbts']/thr['snowblind']:.2f} "
              f"bls/mbts={thr['bls']/thr['mbts']:.2f} online={online:.0f}/s member={a[2]:.2f} snowblind={a[4]:.2f} "
              f"shared={a[5]:.2f} sb/member={a[4]/a[2]:.1f} member/shared={a[2]/a[5]:.2f} committee={a[6]:.0f}/{a[7]:.0f} "
              f"verify/base={v('mbts', p, 'verify')/v('sprint', p, 'verify'):.2f} "
              f"verify_points_share={v('mbts', p, 'pre_verify_points')/full:.2f}")
    sw = [v("mbts", (64, 10, a), "sweep_member_per_sig") for a in SWEEP_A]
    print("sweep member/sig:", sw, "ratio a1/a16 =", round(sw[0] / sw[-1], 1))
    f = [(k[4], round(x[0] / 1e3, 1)) for k, x in OPS.items() if k[4].startswith("fault_")]
    print("faults (ms):", f)


def patch(path):
    text = Path(path).read_text(encoding="utf-8")
    for lab, fn in TABLES.items():
        start = text.index(r"\label{%s}" % lab)
        a = text.index(r"\midrule", start) + len(r"\midrule")
        b = text.index(r"\bottomrule", start)
        text = text[:a] + "\n" + "\n".join(fn()) + "\n" + text[b:]
    Path(path).write_text(text, encoding="utf-8", newline="\n")
    print("patched", path)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    if len(sys.argv) == 3 and sys.argv[1] == "--patch":
        patch(sys.argv[2])
    else:
        for lab, fn in TABLES.items():
            print(f"% {lab}")
            print("\n".join(fn()))
        facts()
