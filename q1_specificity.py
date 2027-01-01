#!/usr/bin/env python3
"""
q1_specificity.py -- POST-FREEZE specificity check for Q1 (logged deviation; the frozen primary results stand).

Question: is the class difference in the primary-cilium program unusual compared with other coherent
biological programs of similar size? Random gene sets are too easy a comparison: any coherent programme
that differs between cell types moves together. So the reference here is Gene Ontology Biological Process terms.

Declared before running (so the output cannot be read after the fact to suit):
  * Reference sets: GO Biological Process terms (human annotations goa_human.gaf, qualifiers containing NOT removed,
    all evidence codes kept), annotations propagated to parent terms through is_a links only.
  * A term is used for a contrast if, after keeping genes detected in both classes, it has between 0.5x and 2x as many
    genes as the primary cilia set has in that contrast.
  * Excluded: terms whose name contains cili*, flagell*, axonem*, or microtubule-based, and terms in which more than
    25% of genes are in the primary cilia set. The number excluded is reported.
  * Each term is scored exactly as the primary analysis scores a gene set (same pseudobulks, same expression-matched
    random-set centring, same donors and weights); only K (random sets per term) is smaller.
  * Reported: where the cilia estimate falls in the distribution of term estimates, two-sided (|estimate|) and
    directional. Reading rule: "cilia-specific" only if the cilia estimate is within the most extreme 5% of reference
    terms in BOTH regions for the same contrast; inside the central 90% means "not unusual for a coherent programme".
    GO terms overlap and nest, so these are descriptive ranks, not independent tests.
Also scored, as a labelled variant: the primary set minus the motile-control genes (which overlap it).

  python q1_specificity.py --config q1_config.json --h5ad FILES --out specificity [--go-dir go]
Downloads go-basic.obo and goa_human.gaf.gz into --go-dir if they are absent.
"""
import argparse, collections, datetime, gzip, hashlib, json, re, sys, urllib.request, zlib
from pathlib import Path
import numpy as np, pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import q1_analysis as q

OBO_URL = "https://current.geneontology.org/ontology/go-basic.obo"
GAF_URL = "https://current.geneontology.org/annotations/goa_human.gaf.gz"
EXCL_NAME = re.compile(r"cili|flagell|axonem|microtubule-based", re.I)


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()[:16]


def fetch(url, dest):
    if dest.exists():
        return
    print(f"downloading {url} ...", flush=True)
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    try:
        with urllib.request.urlopen(req) as r, open(dest, "wb") as f:
            f.write(r.read())
    except Exception as e:
        dest.unlink(missing_ok=True)
        sys.exit(f"Could not download {url}: {e}\nSave it manually as {dest} and run again.")


def parse_obo(path):
    parents, names, obsolete = collections.defaultdict(set), {}, set()
    cur, ns = None, None
    for line in open(path, encoding="utf-8"):
        line = line.rstrip("\n")
        if line == "[Term]":
            cur, ns = None, None
        elif line.startswith("id: GO:"):
            cur = line[4:]
        elif cur and line.startswith("name: "):
            names[cur] = line[6:]
        elif cur and line.startswith("namespace: "):
            ns = line[11:]
            if ns != "biological_process":
                names.pop(cur, None); names[cur] = "__other__"
        elif cur and line.startswith("is_obsolete: true"):
            obsolete.add(cur)
        elif cur and line.startswith("is_a: GO:"):
            parents[cur].add(line[6:16])
    return parents, names, obsolete


def ancestors(term, parents, memo):
    if term in memo:
        return memo[term]
    out = set()
    for p in parents.get(term, ()):
        out.add(p); out |= ancestors(p, parents, memo)
    memo[term] = out
    return out


def go_sets(obo, gaf, data_genes):
    parents, names, obsolete = parse_obo(obo)
    upper = {g.upper(): g for g in data_genes}
    direct = collections.defaultdict(set)
    n_gaf_genes, n_mapped = set(), set()
    opener = gzip.open if str(gaf).endswith(".gz") else open
    with opener(gaf, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith("!"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[8] != "P" or "NOT" in c[3]:
                continue
            n_gaf_genes.add(c[2].upper())
            g = upper.get(c[2].upper())
            if g:
                n_mapped.add(g); direct[c[4]].add(g)
    memo, full = {}, collections.defaultdict(set)
    for t, gs in direct.items():
        for tt in {t} | ancestors(t, parents, memo):
            full[tt] |= gs
    keep = {t: gs for t, gs in full.items() if t in names and names[t] != "__other__" and t not in obsolete}
    return keep, names, len(n_gaf_genes), len(n_mapped)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True); ap.add_argument("--h5ad", nargs="+", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--go-dir", default="go")
    ap.add_argument("--k", type=int, default=50, help="random matched sets per term (centring)")
    ap.add_argument("--size-low", type=float, default=0.5); ap.add_argument("--size-high", type=float, default=2.0)
    ap.add_argument("--obo"); ap.add_argument("--gaf")
    a = ap.parse_args()
    cfg = json.loads(Path(a.config).read_text())
    base = Path(a.config).resolve().parent
    for v in cfg["gene_sets"].values():
        v["file"] = str((base / v["file"]).resolve()) if not Path(v["file"]).is_absolute() else v["file"]
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    gd = Path(a.go_dir); gd.mkdir(parents=True, exist_ok=True)
    obo = Path(a.obo) if a.obo else gd / "go-basic.obo"
    gaf = Path(a.gaf) if a.gaf else gd / "goa_human.gaf.gz"
    if not a.obo: fetch(OBO_URL, obo)
    if not a.gaf: fetch(GAF_URL, gaf)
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
    L = q.log_cpm(C, norm_mask); del C
    gidx = pd.Index(genes)
    terms, names, n_gaf, n_map = go_sets(obo, gaf, list(genes))
    prim = [n for n, v in cfg["gene_sets"].items() if v["role"] == "primary"][0]
    neg = [n for n, v in cfg["gene_sets"].items() if v["role"] == "negative_control"][0]
    cil_all = set(q.read_genes(cfg["gene_sets"][prim]["file"]))
    mot_all = set(q.read_genes(cfg["gene_sets"][neg]["file"]))
    spec = cfg["specs"][0]
    ok_donors = q.cohort_donors(donors, spec)
    P(f"SPECIFICITY CHECK (post-freeze deviation) {datetime.date.today()}; go-basic.obo sha {sha(obo)}; goa_human.gaf.gz sha {sha(gaf)}")
    P(f"GO BP terms with >=1 mapped gene: {len(terms)}; annotated genes in GAF {n_gaf}, present in the data {n_map} ({100*n_map/max(n_gaf,1):.0f}%)\n")
    rows, summ = [], []
    for region in cfg["regions"]:
        for ci, con in enumerate(cfg["contrasts"]):
            pl = plan[(plan.ci == ci) & (plan.region == region) & plan.donor.isin(ok_donors)
                      & (plan.target >= spec["min_nuclei"])]
            if pl.donor.nunique() < cfg["min_donors"]:
                continue
            LA, LB = L[pl.prow_a.values], L[pl.prow_b.values]
            W, _, _ = q.donor_matrix(pl.donor.values, pl.target.values.astype(float))
            fA, fB = det[2 * ci] / max(ncr[2 * ci], 1), det[2 * ci + 1] / max(ncr[2 * ci + 1], 1)
            detected = (fA >= cfg["min_detect"]) & (fB >= cfg["min_detect"])
            mu = 0.5 * (LA.mean(0) + LB.mean(0))
            base_pool = np.where(~np.isin(genes, list(set_genes)) & detected)[0]

            def est(gene_list, tag):
                sidx = np.array([gidx.get_loc(g) for g in gene_list if g in gidx and detected[gidx.get_loc(g)]], dtype=int)
                if len(sidx) < 5:
                    return None, len(sidx)
                pool = np.setdiff1d(base_pool, sidx)
                r = np.random.default_rng([cfg["seed"], zlib.crc32(f"{region}|{con['name']}|{tag}".encode())])
                idx = q.draw_sets(mu, sidx, pool, r, a.k)
                sA, _ = q.score_with(LA, sidx, idx); sB, _ = q.score_with(LB, sidx, idx)
                return float((W @ (sA - sB)).mean()), len(sidx)

            e_cil, n_cil = est(sorted(cil_all), "cilia")
            e_var, n_var = est(sorted(cil_all - mot_all), "cilia")
            lo, hi = a.size_low * n_cil, a.size_high * n_cil
            ref, n_size, n_excl = [], 0, 0
            for t, gs in terms.items():
                ng = sum(1 for g in gs if g in gidx and detected[gidx.get_loc(g)])
                if not (lo <= ng <= hi):
                    continue
                n_size += 1
                if EXCL_NAME.search(names[t]) or len(gs & cil_all) / max(len(gs), 1) > 0.25:
                    n_excl += 1
                    continue
                e, n = est(sorted(gs), t)
                if e is not None:
                    ref.append((t, names[t], n, e))
            R = pd.DataFrame(ref, columns=["go_id", "term", "n_genes", "estimate"])
            R.insert(0, "contrast", con["name"]); R.insert(0, "region", region)
            rows.append(R)
            P(f"=== {region} {con['name']}: cilia set n={n_cil} estimate {e_cil:+.3f}; size window {lo:.0f}-{hi:.0f}; "
              f"{n_size} terms in window, {n_excl} excluded (cilia-related or >25% overlap), {len(R)} reference terms ===")
            v = R.estimate.values
            for lab, e in (("cilia_primary", e_cil), ("primary minus motile-control genes", e_var)):
                two = (1 + np.sum(np.abs(v) >= abs(e))) / (1 + len(v))
                one = (1 + np.sum(v <= e)) / (1 + len(v)) if e < 0 else (1 + np.sum(v >= e)) / (1 + len(v))
                P(f"  {lab}: estimate {e:+.3f}; reference terms median {np.median(v):+.3f}, SD {v.std(ddof=1):.3f}, "
                  f"5th-95th pct {np.percentile(v,5):+.3f}..{np.percentile(v,95):+.3f}, min {v.min():+.3f}, max {v.max():+.3f}")
                P(f"     share of reference terms at least as extreme: two-sided {two:.3f}; same direction {one:.3f}")
                summ.append({"region": region, "contrast": con["name"], "set": lab, "estimate": e,
                             "two_sided_share": two, "same_direction_share": one, "n_ref": len(R)})
            P("  most negative reference terms: " + "; ".join(f"{r.term} ({r.estimate:+.2f})" for r in R.nsmallest(5, 'estimate').itertuples()))
            P("  most positive reference terms: " + "; ".join(f"{r.term} ({r.estimate:+.2f})" for r in R.nlargest(5, 'estimate').itertuples()))
            P()
    if rows:
        pd.concat(rows).to_csv(out / "go_reference_scores.csv", index=False)
    pd.DataFrame(summ).to_csv(out / "specificity_summary.csv", index=False)
    (out / "specificity.txt").write_text("\n".join(lines) + "\n")
    print(f"wrote {out/'specificity.txt'}")


if __name__ == "__main__":
    main()
