#!/usr/bin/env python3
"""
q1_diagnostics.py -- READ-ONLY diagnostics for the Q1 pipeline. It changes no result and no config.
It reuses q1_analysis.py's own functions, re-reads the expression, and asks one question:
is the class difference in a gene set specific to that set, or does it follow a general pattern
(expression level, sequencing depth) that also moves genes we have no reason to expect to move?

  python q1_diagnostics.py --config q1_config.json --h5ad FILES --out diag

Prints and writes diag/diagnostics.txt. No donor identifiers are written.
"""
import argparse, json, sys
from pathlib import Path
import numpy as np, pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import q1_analysis as q


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True); ap.add_argument("--h5ad", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    cfg = json.loads(Path(a.config).read_text())
    base = Path(a.config).resolve().parent
    for v in cfg["gene_sets"].values():
        v["file"] = str((base / v["file"]).resolve()) if not Path(v["file"]).is_absolute() else v["file"]
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    lines = []
    def P(s=""):
        print(s, flush=True); lines.append(s)

    files = sorted(a.h5ad)
    samples, nuc, donors, _, _ = q.scan(files, cfg)
    plan = q.build_plan(samples, cfg, min(s["min_nuclei"] for s in cfg["specs"]))
    genes, C, det, ncr = q.build_pseudobulk(files, cfg, samples, nuc, plan)
    keep = (det / np.maximum(ncr[:, None], 1)).max(axis=0) >= cfg["gene_filter_detect"]
    genes, C, det = np.asarray(genes)[keep], C[:, keep].astype(np.float64), det[:, keep]
    set_genes = {g for v in cfg["gene_sets"].values() for g in q.read_genes(v["file"])}
    norm_mask = ~np.isin(genes, list(set_genes))
    L = q.log_cpm(C, norm_mask)
    libns = C[:, norm_mask].sum(axis=1)          # counts outside every gene set, per pseudobulk row
    gidx = pd.Index(genes)
    spec = cfg["specs"][0]
    ok_donors = q.cohort_donors(donors, spec)
    roles = {r: [n for n, v in cfg["gene_sets"].items() if v["role"] == r] for r in ("primary", "negative_control")}
    prim, neg = roles["primary"][0], roles["negative_control"][0]
    P(f"DIAGNOSTICS (read-only). spec={spec['name']}; primary set={prim}; negative control={neg}\n")

    for region in cfg["regions"]:
        for ci, con in enumerate(cfg["contrasts"]):
            if con["name"] == "PV_minus_CHOL":
                continue
            pl = plan[(plan.ci == ci) & (plan.region == region) & plan.donor.isin(ok_donors)
                      & (plan.target >= spec["min_nuclei"])]
            if pl.donor.nunique() < cfg["min_donors"]:
                continue
            P(f"=== {region} {con['name']}: {pl.donor.nunique()} donors, {len(pl)} pairs ===")
            LA, LB = L[pl.prow_a.values], L[pl.prow_b.values]
            W, dl, _ = q.donor_matrix(pl.donor.values, pl.target.values.astype(float))
            fracA, fracB = det[2 * ci] / max(ncr[2 * ci], 1), det[2 * ci + 1] / max(ncr[2 * ci + 1], 1)
            detected = (fracA >= cfg["min_detect"]) & (fracB >= cfg["min_detect"])
            # per-gene donor-mean class difference and pooled expression
            dg = np.asarray((W @ (LA - LB)).mean(axis=0)).ravel()
            mu = 0.5 * (LA.mean(0) + LB.mean(0))
            # depth: counts outside gene sets, class A / class B (per pair, then median)
            ratio = libns[pl.prow_a.values] / libns[pl.prow_b.values]
            P(f"  depth (counts outside gene sets) class A / class B, median over pairs: {np.median(ratio):.3f}")
            # A. background trend with expression level
            bg = (~np.isin(genes, list(set_genes))) & detected
            edges = np.quantile(mu[bg], np.linspace(0, 1, 9))
            P("  A. background genes (non-set, detected in both classes): mean class difference by expression decile-ish bin")
            P("     bin   mean_logCPM_range   n_genes   mean_diff   | cilia_primary: n  mean_diff   | negative control: n  mean_diff")
            cil = np.isin(genes, q.read_genes(cfg["gene_sets"][prim]["file"])) & detected
            mot = np.isin(genes, q.read_genes(cfg["gene_sets"][neg]["file"])) & detected
            for b in range(8):
                lo, hi = edges[b], edges[b + 1] + (1e-9 if b == 7 else 0)
                m = bg & (mu >= lo) & (mu < hi); mc = cil & (mu >= lo) & (mu < hi); mm = mot & (mu >= lo) & (mu < hi)
                f = lambda x: f"{dg[x].mean():+.3f}" if x.sum() else "   n/a"
                P(f"     {b+1}    {lo:6.2f}..{hi:6.2f}   {m.sum():6d}   {f(m)}     |   {mc.sum():4d} {f(mc)}   |   {mm.sum():3d} {f(mm)}")
            P(f"     overall background mean diff {dg[bg].mean():+.3f}; cilia_primary {dg[cil].mean():+.3f} (n={cil.sum()}); "
              f"negative control {dg[mot].mean():+.3f} (n={mot.sum()})")
            # B. individual negative-control genes
            P("  B. negative-control genes (mean_logCPM, class difference):")
            for g in np.array(genes)[mot]:
                i = gidx.get_loc(g); P(f"     {g:<10} mu {mu[i]:6.2f}  diff {dg[i]:+.3f}")
            # C. how extreme are the set scores relative to random matched sets of the same size?
            pool_idx = np.where(bg)[0]
            for nm, mask in ((prim, cil), (neg, mot)):
                sidx = np.where(mask)[0]
                r = np.random.default_rng(12345)
                idx = q.draw_sets(mu, sidx, pool_idx, r, 1000)
                sA, nA = q.score_with(LA, sidx, idx); sB, nB = q.score_with(LB, sidx, idx)
                est = float((W @ (sA - sB)).mean()); nm_mean = (W @ (nA - nB)).mean(axis=0)
                P(f"  C. {nm}: estimate {est:+.3f}; random matched sets of the same size: SD {nm_mean.std(ddof=1):.3f}, "
                  f"range {nm_mean.min():+.3f}..{nm_mean.max():+.3f}; z = {est / nm_mean.std(ddof=1):+.1f}")
            # D. descriptive only: cilia set restricted to well-expressed genes (upper half of the set by expression)
            sidx = np.where(cil)[0]; hi_half = sidx[mu[sidx] >= np.median(mu[sidx])]; lo_half = sidx[mu[sidx] < np.median(mu[sidx])]
            for nm, s in (("upper-half-expression cilia genes", hi_half), ("lower-half-expression cilia genes", lo_half)):
                r = np.random.default_rng(777)
                idx = q.draw_sets(mu, s, pool_idx, r, 500)
                sA, _ = q.score_with(LA, s, idx); sB, _ = q.score_with(LB, s, idx)
                P(f"  D. {nm} (n={len(s)}): estimate {float((W @ (sA - sB)).mean()):+.3f}   [descriptive, not a replacement analysis]")
            P()
    (out / "diagnostics.txt").write_text("\n".join(lines) + "\n")
    print(f"wrote {out/'diagnostics.txt'}")


if __name__ == "__main__":
    main()
