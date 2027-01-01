#!/usr/bin/env python3
"""
q1_analysis.py  --  Plan C, Question Q1

Does the primary-cilium gene program differ between striatal cholinergic interneurons,
PV interneurons and projection neurons (D1+D2 SPN) within the same donors?

Everything that can change a result is in one JSON config (frozen and hashed before
expression is opened). The script has two stages:

  --eligibility-only   reads obs tables only (no expression). Prints how many donors can
                       enter each contrast under each cohort and threshold, and checks gene
                       symbols and gene-set overlap. Run this, decide, then freeze the config.
  (default)            reads expression, builds pseudobulk, scores, tests, writes results.

Design choices that matter (see the plan doc for the reasoning):
  * Unit = donor x library x class pseudobulk (library = one h5ad file). A class contrast is
    taken WITHIN a donor x library sample, so batch cancels out of the contrast. Files of the
    same village (GEX, GEMX, _redo, _29k/_40k) are separate libraries; run the duplicate check
    first, because a _redo file may re-contain nuclei from its original.
  * Equal nuclei per side: in each pair the larger class is randomly down-sampled to the
    size of the smaller, so depth and noise cannot differ by construction.
  * Score = mean logCPM of the gene set minus the mean logCPM of expression-matched random
    gene sets. Matching uses the POOLED expression of the two classes in the contrast and the
    same random sets are used for both classes (class-specific matching would match a real
    class difference away; the synthetic test caught this).
  * Inference is across donors (paired). The random matched sets give a set-level null.
  * Outcomes: supported / opposite / differs / equivalent / inconclusive.

Donor IDs are never printed. Donor-level tables use anonymous labels.
"""
import argparse
import hashlib
import json
import sys
import time
import warnings
import zlib
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

Y_GENES = {"UTY", "KDM5D", "DDX3Y", "EIF1AY", "RPS4Y1", "RPS4Y2", "ZFY", "USP9Y", "NLGN4Y",
           "TXLNGY", "TBL1Y", "PCDH11Y", "AMELY", "TMSB4Y", "SRY", "SHOX", "XIST", "TSIX"}
NA_STR = {"", "na", "nan", "none", "<na>", "null", "nat"}


def excluded(g):
    return g in Y_GENES or g.startswith(("MT-", "MRPL", "MRPS")) or \
        (g[:3] in ("RPL", "RPS") and g[3:4].isdigit())


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_genes(path):
    out = []
    for line in Path(path).read_text().splitlines():
        line = line.split("#")[0].strip()
        if line:
            out.append(line)
    return list(dict.fromkeys(out))


# --------------------------------------------------------------------------- h5ad readers
def _decode(arr):
    arr = np.asarray(arr)
    if arr.dtype.kind == "S":
        return np.char.decode(arr, "utf-8").astype(object)
    if arr.dtype.kind == "O":
        return np.array([x.decode("utf-8") if isinstance(x, bytes) else x for x in arr], dtype=object)
    return arr.astype(object) if arr.dtype.kind == "U" else arr


def h5col(grp, key):
    obj = grp[key]
    if isinstance(obj, h5py.Dataset):
        return _decode(obj[:])
    if "codes" in obj and "categories" in obj:
        codes = obj["codes"][:].astype(np.int64)
        cats = np.append(np.asarray(_decode(obj["categories"][:]), dtype=object), None)
        return cats[codes]
    if "values" in obj and "mask" in obj:
        v = np.asarray(_decode(obj["values"][:]), dtype=object).copy()
        v[obj["mask"][:].astype(bool)] = None
        return v
    raise ValueError(f"unsupported column layout for '{key}'")


def as_bool(v):
    return np.array([(x is not None) and str(x).strip().lower() in ("true", "1", "1.0", "yes", "t")
                     for x in v], dtype=bool)


def not_na(v):
    out = []
    for x in v:
        if x is None or (isinstance(x, float) and np.isnan(x)):
            out.append(False)
        else:
            out.append(str(x).strip().lower() not in NA_STR)
    return np.array(out, dtype=bool)


def read_obs(path, cfg):
    C = cfg["columns"]
    with h5py.File(path, "r") as h:
        obs = h["obs"]
        avail = set(obs.keys())
        for req in ("donor", "label", "region"):
            if C[req] not in avail:
                sys.exit(f"{Path(path).name}: obs column '{C[req]}' (config columns.{req}) not found. "
                         f"Available: {sorted(avail)}")
        n = len(h5col(obs, C["label"]))
        df = pd.DataFrame({"donor": h5col(obs, C["donor"]).astype(str),
                           "region": h5col(obs, C["region"]).astype(str),
                           "label": h5col(obs, C["label"])})
        # The pairing unit is the LIBRARY (one file = village x assay x region [x suffix]), not the
        # village: a village can have GEX, GEMX and re-run files that are separate libraries.
        stem = Path(path).stem
        df["village"] = stem if cfg.get("pair_unit", "library") == "library" else stem.split("_")[0]
        missing = []
        for key, out, fn in (("metadata_exclusion", "meta_excl", not_na), ("ctp_sample", "ctp_sample", as_bool),
                             ("ctp_donor", "ctp_donor", as_bool), ("gex_donor", "gex_donor", as_bool)):
            if C.get(key) in avail:
                df[out] = fn(h5col(obs, C[key]))
            else:
                df[out] = False
                missing.append(C.get(key))
        for name, col in cfg["covariates"]["numeric"].items():
            df[name] = pd.to_numeric(pd.Series(h5col(obs, col)), errors="coerce").values if col in avail else np.nan
        for name, col in cfg["covariates"].get("categorical", {}).items():
            df[name] = h5col(obs, col).astype(str) if col in avail else "NA"
    return df, missing


def read_var_names(path, cfg):
    with h5py.File(path, "r") as h:
        var = h["var"]
        gc = cfg["columns"].get("gene")
        if gc and gc in var:
            names = h5col(var, gc)
        else:
            idx = var.attrs.get("_index", "_index")
            idx = idx.decode() if isinstance(idx, bytes) else idx
            names = _decode(var[idx][:])
        return pd.Index(np.asarray(names).astype(str)), sorted(var.keys())


# --------------------------------------------------------------------------- stage A: obs scan
def scan(files, cfg):
    label2cls = {}
    for c, labs in cfg["classes"].items():
        for lab in labs:
            if lab in label2cls:
                sys.exit(f"label '{lab}' is listed in two classes")
            label2cls[lab] = c
    regions = set(cfg["regions"])
    key_to_sid, flags_ctp = {}, {}
    nuc_parts, donor_parts, all_regions, all_labels = [], [], set(), set()
    cov_names = list(cfg["covariates"]["numeric"]) + list(cfg["covariates"].get("categorical", {}))
    for fid, p in enumerate(files):
        df, missing = read_obs(p, cfg)
        if missing and fid == 0:
            warnings.warn(f"flag columns not found (treated as False): {missing}")
        all_regions |= set(df.region.unique())
        all_labels |= set(map(str, df.label.unique()))
        agg = {"meta_excl": "max", "ctp_donor": "max", "gex_donor": "max"}
        for nm in cfg["covariates"]["numeric"]:
            agg[nm] = "mean"
        for nm in cfg["covariates"].get("categorical", {}):
            agg[nm] = "first"
        donor_parts.append(df.groupby("donor").agg(agg))
        df["cls"] = df["label"].map(label2cls)
        df["row"] = np.arange(len(df))
        sub = df[df.cls.notna() & df.region.isin(regions)]
        if sub.empty:
            continue
        grp = sub.groupby(["donor", "village", "region", "cls"], sort=False)
        gid = grp.ngroup().values
        first = sub.assign(gid=gid).drop_duplicates("gid")
        ctp = sub.assign(gid=gid).groupby("gid")["ctp_sample"].max()
        gid2sid = np.zeros(gid.max() + 1, dtype=np.int64)
        for g, d, v, r, c in zip(first.gid, first.donor, first.village, first.region, first.cls):
            sid = key_to_sid.setdefault((d, v, r, c), len(key_to_sid))
            gid2sid[g] = sid
            flags_ctp[sid] = flags_ctp.get(sid, False) or bool(ctp[g])
        u = np.random.default_rng([cfg["seed"], fid]).random(len(sub))
        nuc_parts.append(pd.DataFrame({"fid": np.int32(fid), "row": sub.row.values.astype(np.int64),
                                       "sid": gid2sid[gid], "u": u}))
    nuc = pd.concat(nuc_parts, ignore_index=True)
    samples = pd.DataFrame(list(key_to_sid.keys()), columns=["donor", "village", "region", "cls"])
    samples["n"] = np.bincount(nuc.sid.values, minlength=len(samples))
    samples["ctp_sample"] = [flags_ctp[i] for i in range(len(samples))]
    nuc["rank"] = (nuc.groupby("sid")["u"].rank(method="first") - 1).astype(np.int64)
    donors = pd.concat(donor_parts).groupby(level=0).agg(
        {**{k: "max" for k in ("meta_excl", "ctp_donor", "gex_donor")},
         **{k: "mean" for k in cfg["covariates"]["numeric"]},
         **{k: "first" for k in cfg["covariates"].get("categorical", {})}})
    return samples, nuc, donors, sorted(all_regions), sorted(all_labels)


def cohort_donors(donors, spec):
    c = spec["cohort"]
    if c == "all":
        m = np.ones(len(donors), bool)
    elif c == "metadata_core":
        m = ~donors.meta_excl.values
    elif c == "metadata_core_qc_clean":
        m = ~donors.meta_excl.values & ~donors.ctp_donor.values & ~donors.gex_donor.values
    else:
        sys.exit(f"unknown cohort '{c}'")
    if spec.get("pmi_max") is not None:
        m &= (donors["pmi"].values <= spec["pmi_max"])
    return set(donors.index[m])


def build_plan(samples, cfg, min_n):
    """One row per pair (donor x village x region x contrast), both sides at the same target n."""
    pairs = []
    for ci, c in enumerate(cfg["contrasts"]):
        for region in cfg["regions"]:
            s = samples[(samples.region == region) & (samples.n >= min_n)]
            a = s[s.cls == c["a"]].reset_index().set_index(["donor", "village"])
            b = s[s.cls == c["b"]].reset_index().set_index(["donor", "village"])
            m = a[["index", "n", "ctp_sample"]].join(b[["index", "n", "ctp_sample"]], how="inner",
                                                     lsuffix="_a", rsuffix="_b").reset_index()
            if m.empty:
                continue
            pairs.append(pd.DataFrame({"ci": ci, "contrast": c["name"], "region": region, "donor": m.donor,
                                       "village": m.village, "sid_a": m.index_a, "sid_b": m.index_b,
                                       "n_a": m.n_a, "n_b": m.n_b, "target": np.minimum(m.n_a, m.n_b),
                                       "ctp": m.ctp_sample_a | m.ctp_sample_b}))
    plan = pd.concat(pairs, ignore_index=True)
    plan["prow_a"] = 2 * np.arange(len(plan))
    plan["prow_b"] = plan.prow_a + 1
    return plan


def print_eligibility(samples, donors, cfg, regions_seen, labels_seen):
    print("\nregions found in obs:", regions_seen)
    print("class labels found in obs that map to a class:",
          [l for l in labels_seen if any(l in v for v in cfg["classes"].values())])
    missing = [l for v in cfg["classes"].values() for l in v if l not in labels_seen]
    if missing:
        print("!! configured labels NOT found in obs:", missing)
    print(f"\ndonors in obs: {len(donors)} | metadata-flagged: {int(donors.meta_excl.sum())} | "
          f"ctp_outlier_donor: {int(donors.ctp_donor.sum())} | gex_outlier_donor: {int(donors.gex_donor.sum())}")
    for region in cfg["regions"]:
        s = samples[samples.region == region]
        if s.empty:
            print(f"\n!! region '{region}' (config) has no labelled nuclei; regions in obs: {regions_seen}")
            continue
        vpd = s.groupby("donor").village.nunique()
        print(f"\n=== region {region}: {s.donor.nunique()} donors with a labelled class, "
              f"{'libraries' if cfg.get('pair_unit', 'library') == 'library' else 'villages'} per donor median {vpd.median():.0f} (max {vpd.max()})")
        print("  per-class nuclei:", {c: int(s[s.cls == c].n.sum()) for c in cfg["classes"]})
        seen = set()
        for spec in cfg["specs"]:
            key = (spec["cohort"], spec.get("pmi_max"))
            if key in seen:
                continue
            seen.add(key)
            ok = cohort_donors(donors, spec)
            for min_n in (10, 20):
                row = []
                t0 = s[s.donor.isin(ok)]
                if spec["cohort"] == "metadata_core_qc_clean":
                    t0 = t0[~t0.ctp_sample]
                t = t0[t0.n >= min_n]
                pool = t0.groupby(["donor", "cls"]).n.sum().unstack().fillna(0)
                for c in cfg["contrasts"]:
                    a = t[t.cls == c["a"]].set_index(["donor", "village"]).index
                    b = t[t.cls == c["b"]].set_index(["donor", "village"]).index
                    pr = a.intersection(b)
                    pooled = int(((pool.get(c["a"], 0) >= min_n) & (pool.get(c["b"], 0) >= min_n)).sum()) \
                        if not pool.empty else 0
                    row.append(f"{c['name']}: {len(set(d for d, _ in pr))} donors/{len(pr)} pairs "
                               f"(pooled over all files: {pooled})")
                tag = spec["cohort"] + (f" pmi<={spec['pmi_max']}" if spec.get("pmi_max") is not None else "")
                print(f"  cohort={tag:<34} min_nuclei={min_n:<3} " + " | ".join(row))


# --------------------------------------------------------------------------- stage B: expression
def build_pseudobulk(files, cfg, samples, nuc, plan):
    n_sid = len(samples)
    n_prow = 2 * len(plan)
    ncon = len(cfg["contrasts"])
    prow_of = np.full((ncon, n_sid), -1, dtype=np.int64)
    target_of = np.zeros((ncon, n_sid), dtype=np.int64)
    role_of = np.zeros((ncon, n_sid), dtype=np.int64)
    for r in plan.itertuples():
        prow_of[r.ci, r.sid_a] = r.prow_a
        prow_of[r.ci, r.sid_b] = r.prow_b
        target_of[r.ci, [r.sid_a, r.sid_b]] = r.target
        role_of[r.ci, r.sid_a], role_of[r.ci, r.sid_b] = 0, 1
    ref_genes, C, det, ncr, cnt = None, None, None, np.zeros(2 * ncon), np.zeros(n_prow, dtype=np.int64)
    checked = False
    for fid, p in enumerate(files):
        t0 = time.time()
        names, _ = read_var_names(p, cfg)
        first_ok = ~np.asarray(names.duplicated())
        if ref_genes is None:
            ref_genes = names[first_ok]
            C = np.zeros((n_prow, len(ref_genes)), dtype=np.float32)
            det = np.zeros((2 * ncon, len(ref_genes)), dtype=np.float32)
        pos = ref_genes.get_indexer(names)
        use = first_ok & (pos >= 0)
        fcols, rpos = np.where(use)[0], pos[use]
        identity = len(fcols) == len(names) and np.array_equal(rpos, np.arange(len(names))) \
            and len(ref_genes) == len(names)
        S = None if identity else sp.csr_matrix((np.ones(len(fcols), np.float32), (np.arange(len(fcols)), rpos)),
                                                shape=(len(fcols), len(ref_genes)))
        nf = nuc[nuc.fid == fid]
        rows_l, prow_l, crid_l = [], [], []
        for ci in range(ncon):
            pr = prow_of[ci, nf.sid.values]
            ok = (pr >= 0) & (nf["rank"].values < target_of[ci, nf.sid.values])
            rows_l.append(nf.row.values[ok]); prow_l.append(pr[ok])
            crid_l.append(2 * ci + role_of[ci, nf.sid.values[ok]])
        rows_s, prow_s, crid_s = map(np.concatenate, (rows_l, prow_l, crid_l))
        if len(rows_s) == 0:
            continue
        order = np.argsort(rows_s, kind="stable")
        rows_s, prow_s, crid_s = rows_s[order], prow_s[order], crid_s[order]
        with h5py.File(p, "r") as h:
            X = h["X"]
            dense = isinstance(X, h5py.Dataset)
            if not dense:
                if X.attrs.get("encoding-type", b"") not in ("csr_matrix", b"csr_matrix"):
                    sys.exit(f"{Path(p).name}: X is not CSR; row-chunked reading needs CSR")
                G0 = int(X.attrs["shape"][1])
                indptr = X["indptr"][:]
                n_rows = len(indptr) - 1
            else:
                n_rows, G0 = X.shape
            chunk = cfg.get("chunk_rows", 10000)
            for s in range(0, n_rows, chunk):
                e = min(n_rows, s + chunk)
                lo, hi = np.searchsorted(rows_s, [s, e])
                if hi == lo:
                    continue
                if dense:
                    M = sp.csr_matrix(X[s:e])
                else:
                    a0, a1 = indptr[s], indptr[e]
                    M = sp.csr_matrix((X["data"][a0:a1], X["indices"][a0:a1], indptr[s:e + 1] - a0),
                                      shape=(e - s, G0))
                if not checked:
                    d = M.data[:5000]
                    if len(d) and not np.allclose(d, np.round(d)):
                        warnings.warn("X is not integer counts; values are summed as given")
                    checked = True
                M = M[rows_s[lo:hi] - s][:, fcols]
                if S is not None:
                    M = M @ S
                loc_p, loc_c = prow_s[lo:hi], crid_s[lo:hi]
                up, inv = np.unique(loc_p, return_inverse=True)
                Gm = sp.csr_matrix((np.ones(len(inv), np.float32), (inv, np.arange(len(inv)))),
                                   shape=(len(up), len(inv)))
                C[up] += (Gm @ M).toarray().astype(np.float32)
                cnt[up] += np.bincount(inv, minlength=len(up))
                B = M.copy()
                B.data = np.ones_like(B.data)
                Gc = sp.csr_matrix((np.ones(len(loc_c), np.float32), (loc_c, np.arange(len(loc_c)))),
                                   shape=(2 * ncon, len(loc_c)))
                det += (Gc @ B).toarray().astype(np.float32)
                ncr += np.bincount(loc_c, minlength=2 * ncon)
        print(f"  file {fid + 1}/{len(files)} read in {time.time() - t0:.0f}s", flush=True)
    want = np.repeat(plan.target.values, 2)
    if not np.array_equal(cnt, want):
        sys.exit("internal check failed: nuclei accumulated per sample differ from the plan")
    return ref_genes, C, det, ncr


# --------------------------------------------------------------------------- normalisation
def _tmm_pair(obs, ref, logratio_trim=0.3, sum_trim=0.05):
    nO, nR = obs.sum(), ref.sum()
    keep = (obs > 0) & (ref > 0)
    if keep.sum() < 10:
        return 1.0
    o, r = obs[keep], ref[keep]
    logR = np.log2((o / nO) / (r / nR))
    absE = 0.5 * (np.log2(o / nO) + np.log2(r / nR))
    v = (nO - o) / nO / o + (nR - r) / nR / r
    n = len(logR)
    loL, hiL = int(np.floor(n * logratio_trim)) + 1, n + 1 - (int(np.floor(n * logratio_trim)) + 1)
    loS, hiS = int(np.floor(n * sum_trim)) + 1, n + 1 - (int(np.floor(n * sum_trim)) + 1)
    rL, rS = stats.rankdata(logR), stats.rankdata(absE)
    k = (rL >= loL) & (rL <= hiL) & (rS >= loS) & (rS <= hiS)
    if k.sum() == 0:
        return 1.0
    return float(2.0 ** (np.sum(logR[k] / v[k]) / np.sum(1.0 / v[k])))


def tmm_factors(C):
    lib = C.sum(axis=1)
    f75 = np.array([np.quantile(c / l, 0.75) if l > 0 else 0 for c, l in zip(C, lib)])
    ref = int(np.argmax(lib)) if np.all(f75 == 0) else int(np.argmin(np.abs(f75 - f75.mean())))
    f = np.array([1.0 if i == ref else _tmm_pair(C[i], C[ref]) for i in range(len(C))])
    return f / np.exp(np.mean(np.log(f)))


def log_cpm(C, norm_mask, prior=2.0):
    N = C[:, norm_mask]
    lib = N.sum(axis=1) * tmm_factors(N)
    pc = prior * lib / lib.mean()
    return np.log2((C + pc[:, None]) / (lib + 2 * pc)[:, None] * 1e6)


# --------------------------------------------------------------------------- scoring
def draw_sets(mu, set_idx, pool_idx, rng, K, nbins=20):
    """K random gene sets, each gene matched to a set gene on expression level `mu`.
    `mu` must NOT be class-specific: it is the pooled mean of the two classes being compared,
    otherwise a real class difference in the set is matched away."""
    pv = mu[pool_idx]
    edges = np.quantile(pv, np.linspace(0, 1, nbins + 1)[1:-1])
    pool_bin = np.searchsorted(edges, pv)
    set_bin = np.searchsorted(edges, mu[set_idx])
    members = [pool_idx[pool_bin == b] for b in range(nbins)]
    idx = np.empty((len(set_idx), K), dtype=np.int64)
    for i, b in enumerate(set_bin):
        m = members[b]
        if len(m) == 0:
            m = members[int(np.argmin([abs(b - j) if len(members[j]) else 99 for j in range(nbins)]))]
        idx[i] = rng.choice(m, K)
    return idx


def score_with(Lr, set_idx, idx):
    """score = mean logCPM(set) - mean over the K matched random sets; also returns each
    random set's own score (centred on the same mean) for the set-level null."""
    null = np.empty((Lr.shape[0], idx.shape[1]))
    for k in range(idx.shape[1]):
        null[:, k] = Lr[:, idx[:, k]].mean(axis=1)
    mnull = null.mean(axis=1, keepdims=True)
    return Lr[:, set_idx].mean(axis=1) - mnull[:, 0], null - mnull


def donor_matrix(donor_arr, w):
    codes, uniq = pd.factorize(donor_arr)
    wsum = np.bincount(codes, weights=w)
    W = sp.csr_matrix((w / wsum[codes], (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
    return W, uniq, wsum


def infer(d, w, margin, pred, rng, n_boot, n_perm):
    n = len(d)
    w = np.ones(n) if w is None else np.asarray(w, float)
    est = float(np.sum(w * d) / w.sum())
    idx = rng.integers(0, n, (n_boot, n))
    bm = (w[idx] * d[idx]).sum(1) / w[idx].sum(1)
    b95, b90 = np.percentile(bm, [2.5, 97.5]), np.percentile(bm, [5, 95])
    signs = rng.choice([-1.0, 1.0], (n_perm, n))
    pm = (signs * w * d).sum(1) / w.sum()
    p_perm = float((1 + np.sum(np.abs(pm) >= abs(est))) / (1 + n_perm))
    out = {"n_donors": int(n), "estimate": est, "sd_donor": float(d.std(ddof=1)),
           "boot_ci95": [float(b95[0]), float(b95[1])], "p_signflip": p_perm}
    if np.allclose(w, w[0]):
        se = d.std(ddof=1) / np.sqrt(n)
        c95, c90 = stats.t.ppf(0.975, n - 1) * se, stats.t.ppf(0.95, n - 1) * se
        ci95, ci90 = (est - c95, est + c95), (est - c90, est + c90)
        out.update({"ci95": list(ci95), "ci90": list(ci90), "dz": float(est / d.std(ddof=1)),
                    "p_t": float(2 * stats.t.sf(abs(est / se), n - 1)), "ci_basis": "t"})
    else:
        ci95, ci90 = tuple(b95), tuple(b90)
        out.update({"ci95": list(ci95), "ci90": list(ci90), "ci_basis": "bootstrap"})
    excl0 = ci95[0] > 0 or ci95[1] < 0
    if excl0:
        sign = "+" if est > 0 else "-"
        out["outcome"] = "differs" if pred is None else ("supported" if sign == pred else "opposite")
        out["direction"] = sign
        out["smaller_than_margin"] = bool(ci95[0] > -margin and ci95[1] < margin)
    elif ci90[0] > -margin and ci90[1] < margin:
        out["outcome"] = "equivalent"
    else:
        out["outcome"] = "inconclusive"
    return out


def adjust(dvec, donor_labels, donors, cfg):
    cov = donors.loc[donor_labels]
    cols, parts = [], []
    for nm in cfg["covariates"]["numeric"]:
        v = cov[nm].astype(float)
        parts.append(v.values)
        cols.append(nm)
    X = np.column_stack(parts) if parts else np.empty((len(dvec), 0))
    cat = pd.get_dummies(cov[list(cfg["covariates"].get("categorical", {}))], drop_first=True).astype(float) \
        if cfg["covariates"].get("categorical") else pd.DataFrame(index=cov.index)
    X = np.column_stack([X, cat.values]) if cat.shape[1] else X
    ok = ~np.isnan(X).any(axis=1)
    X, y = X[ok], np.asarray(dvec)[ok]
    keep = X.std(axis=0) > 0
    X = X[:, keep]
    if len(y) < X.shape[1] + 15:
        return {"status": "too few donors with complete covariates", "n_donors": int(len(y))}
    X = (X - X.mean(0)) / X.std(0)
    D = np.column_stack([np.ones(len(y)), X])
    beta, *_ = np.linalg.lstsq(D, y, rcond=None)
    res = y - D @ beta
    dof = len(y) - D.shape[1]
    s2 = res @ res / dof
    se = np.sqrt(s2 * np.linalg.inv(D.T @ D)[0, 0])
    t = stats.t.ppf(0.975, dof)
    return {"n_donors": int(len(y)), "adjusted_estimate": float(beta[0]),
            "ci95": [float(beta[0] - t * se), float(beta[0] + t * se)], "n_covariate_terms": int(D.shape[1] - 1)}


def run_analyses(cfg, plan, L, genes, det, ncr, donors, out_dir, rng_seed):
    gs_cfg = cfg["gene_sets"]
    sets = {n: [g for g in read_genes(v["file"])] for n, v in gs_cfg.items()}
    all_set_genes = {g for v in sets.values() for g in v}
    gidx = pd.Index(genes)
    base_pool_ok = np.array([g not in all_set_genes and not excluded(g) for g in genes])
    min_det = cfg["min_detect"]
    results, table = {}, []
    donor_rows = []
    pmax_cache = {}
    for spec in cfg["specs"]:
        ok_donors = cohort_donors(donors, spec)
        for region in cfg["regions"]:
            for ci, con in enumerate(cfg["contrasts"]):
                pl = plan[(plan.ci == ci) & (plan.region == region) & plan.donor.isin(ok_donors)
                          & (plan.target >= spec["min_nuclei"])]
                if spec["cohort"] == "metadata_core_qc_clean":
                    pl = pl[~pl.ctp]
                if spec.get("drop_village"):
                    pl = pl[pl.village.str.split("_").str[0] != spec["drop_village"]]
                if pl.donor.nunique() < cfg["min_donors"]:
                    results[f"{spec['name']}|{region}|{con['name']}"] = {"status": "too few donors",
                                                                        "n_donors": int(pl.donor.nunique())}
                    continue
                fracA, fracB = det[2 * ci] / max(ncr[2 * ci], 1), det[2 * ci + 1] / max(ncr[2 * ci + 1], 1)
                detected = (fracA >= min_det) & (fracB >= min_det)
                pool_idx = np.where(base_pool_ok & detected)[0]
                LA, LB = L[pl.prow_a.values], L[pl.prow_b.values]
                W, dlabels, wsum = donor_matrix(pl.donor.values, pl.target.values.astype(float))
                wdon = wsum if spec.get("weighting") == "nuclei" else None
                for gname, gcfg in gs_cfg.items():
                    present = [g for g in sets[gname] if g in gidx and detected[gidx.get_loc(g)]]
                    res = {"gene_set": gname, "role": gcfg["role"], "n_set_genes_listed": len(sets[gname]),
                           "n_set_genes_used": len(present), "n_pairs": int(len(pl)),
                           "n_donors": int(len(dlabels))}
                    if len(present) < cfg["min_set_genes"]:
                        res["status"] = "not evaluable (too few detected genes)"
                        results[f"{spec['name']}|{region}|{con['name']}|{gname}"] = res
                        continue
                    sidx = gidx.get_indexer(present)
                    seeds = [rng_seed, zlib.crc32(f"{spec['name']}|{region}|{con['name']}|{gname}".encode())]
                    r = np.random.default_rng(seeds)
                    mu = 0.5 * (LA.mean(axis=0) + LB.mean(axis=0))
                    idx = draw_sets(mu, sidx, pool_idx, r, cfg["n_null"])
                    sA, nA = score_with(LA, sidx, idx)
                    sB, nB = score_with(LB, sidx, idx)
                    d_donor = W @ (sA - sB)
                    expect = gcfg.get("expect", {}).get(con["name"]) if gcfg["role"] == "positive_control" \
                        else con.get("predicted")
                    inf = infer(d_donor, wdon, cfg["equivalence_margin"], expect, r, cfg["n_boot"], cfg["n_perm"])
                    null_c = (W @ (nA - nB))
                    if wdon is None:
                        null_mean = null_c.mean(axis=0)
                    else:
                        null_mean = (wdon[:, None] * null_c).sum(0) / wdon.sum()
                    inf["set_level_p"] = float((1 + np.sum(np.abs(null_mean) >= abs(inf["estimate"]))) /
                                               (1 + len(null_mean)))
                    inf["random_set_sd_of_mean_contrast"] = float(null_mean.std(ddof=1))
                    res.update(inf)
                    res["predicted_sign"] = expect
                    if gcfg["role"] == "primary" and spec["name"] == cfg["specs"][0]["name"]:
                        res["adjusted"] = adjust(d_donor, dlabels, donors, cfg)
                        if spec["name"] == cfg["specs"][0]["name"]:
                            bat = pl.village.str.split("_").str[0].values   # village = file-name prefix
                            vs = sorted(set(bat))
                            loo = []
                            for v in vs:
                                km = bat != v
                                p2 = pl[km]
                                if p2.donor.nunique() >= cfg["min_donors"]:
                                    W2, _, _ = donor_matrix(p2.donor.values, p2.target.values.astype(float))
                                    dd = W2 @ (sA - sB)[km]
                                    loo.append(float(dd.mean()))
                            if loo:
                                res["leave_one_village_out"] = {"n_villages": len(vs), "min": min(loo), "max": max(loo)}
                        for lab, val in zip(dlabels, d_donor):
                            donor_rows.append({"region": region, "contrast": con["name"], "gene_set": gname,
                                               "donor": lab, "difference": float(val)})
                    results[f"{spec['name']}|{region}|{con['name']}|{gname}"] = res
                    table.append({"spec": spec["name"], "region": region, "contrast": con["name"],
                                  "gene_set": gname, "role": gcfg["role"], "n_donors": res["n_donors"],
                                  "estimate": res["estimate"], "ci95_lo": res["ci95"][0], "ci95_hi": res["ci95"][1],
                                  "p_t": res.get("p_t", np.nan), "p_signflip": res["p_signflip"],
                                  "set_level_p": res["set_level_p"], "outcome": res["outcome"],
                                  "set_genes_used": len(present)})
    return results, pd.DataFrame(table), pd.DataFrame(donor_rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--h5ad", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--eligibility-only", action="store_true")
    ap.add_argument("--hash-inputs", action="store_true", help="SHA256 every input file (slow for 22 GB)")
    a = ap.parse_args()
    cfg = json.loads(Path(a.config).read_text())
    base = Path(a.config).resolve().parent
    for v in cfg["gene_sets"].values():
        v["file"] = str((base / v["file"]).resolve()) if not Path(v["file"]).is_absolute() else v["file"]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    files = sorted(a.h5ad)

    print(f"Reading obs from {len(files)} files ...", flush=True)
    samples, nuc, donors, regions_seen, labels_seen = scan(files, cfg)
    print_eligibility(samples, donors, cfg, regions_seen, labels_seen)
    names, var_cols = read_var_names(files[0], cfg)
    print(f"\nvar columns: {var_cols}\nfirst 5 gene names: {list(names[:5])}  (n genes {len(names)})")
    for gname, gcfg in cfg["gene_sets"].items():
        if not Path(gcfg["file"]).exists():
            print(f"  gene set {gname:<16} role={gcfg['role']:<16} FILE MISSING: {gcfg['file']}")
            continue
        gl = read_genes(gcfg["file"])
        print(f"  gene set {gname:<16} role={gcfg['role']:<16} listed {len(gl):4d}  "
              f"found in var {int(np.isin(gl, names).sum()):4d}")
    if a.eligibility_only:
        return

    plan = build_plan(samples, cfg, min(s["min_nuclei"] for s in cfg["specs"]))
    print(f"\nplan: {len(plan)} pairs, {plan.donor.nunique()} donors. Reading expression ...", flush=True)
    genes, C, det, ncr = build_pseudobulk(files, cfg, samples, nuc, plan)
    frac = det / np.maximum(ncr[:, None], 1)
    keep = frac.max(axis=0) >= cfg["gene_filter_detect"]
    genes, C, det = genes[keep], C[:, keep], det[:, keep]
    set_genes = {g for v in cfg["gene_sets"].values() for g in read_genes(v["file"])}
    norm_mask = ~np.isin(genes, list(set_genes))
    print(f"genes kept {keep.sum()} of {len(keep)}; normalising {C.shape[0]} samples ...", flush=True)
    L = log_cpm(C.astype(np.float64), norm_mask).astype(np.float32)
    del C
    print("scoring ...", flush=True)
    results, table, drows = run_analyses(cfg, plan, L, np.asarray(genes), det, ncr, donors, out, cfg["seed"])

    # cross-region agreement for the primary contrast / primary gene set
    prim = [n for n, v in cfg["gene_sets"].items() if v["role"] == "primary"][0]
    agree = {}
    if not drows.empty and len(cfg["regions"]) > 1:
        for con in cfg["contrasts"]:
            t = drows[(drows.contrast == con["name"]) & (drows.gene_set == prim)]
            pv = t.pivot_table(index="donor", columns="region", values="difference")
            if pv.shape[1] == 2 and pv.dropna().shape[0] >= 10:
                pv = pv.dropna()
                r, p = stats.spearmanr(pv.iloc[:, 0], pv.iloc[:, 1])
                agree[con["name"]] = {"n_shared_donors": int(len(pv)), "spearman_r": float(r), "p": float(p),
                                      "means": {c: float(pv[c].mean()) for c in pv.columns}}
    results["cross_region_agreement"] = agree

    # validity: positive and negative controls in the primary spec
    pname = cfg["specs"][0]["name"]
    val = {}
    for region in cfg["regions"]:
        pos = [v for k, v in results.items() if k.startswith(f"{pname}|{region}|") and isinstance(v, dict)
               and v.get("role") == "positive_control" and v.get("predicted_sign")]
        neg = [v for k, v in results.items() if k.startswith(f"{pname}|{region}|") and isinstance(v, dict)
               and v.get("role") == "negative_control" and "outcome" in v]
        val[region] = {"positive_controls_evaluated": len(pos),
                       "positive_controls_passed": sum(v["outcome"] == "supported" for v in pos),
                       "negative_controls_evaluated": len(neg),
                       "negative_controls_equivalent_or_null": sum(v["outcome"] in ("equivalent", "inconclusive") or
                                                                   v.get("smaller_than_margin", False) for v in neg)}
        val[region]["pipeline_validated"] = bool(pos) and val[region]["positive_controls_passed"] == len(pos)
    results["validity"] = val

    inputs = {"config_sha256": sha256(a.config), "script_sha256": sha256(__file__),
              "gene_set_sha256": {n: sha256(v["file"]) for n, v in cfg["gene_sets"].items()},
              "files": {Path(p).name: (sha256(p) if a.hash_inputs else Path(p).stat().st_size) for p in files},
              "files_hash_type": "sha256" if a.hash_inputs else "size_bytes"}
    (out / "results.json").write_text(json.dumps({"inputs": inputs, "results": results}, indent=2, default=float))
    table.to_csv(out / "results_table.csv", index=False)
    if not drows.empty:
        codes = {d: f"donor_{i:04d}" for i, d in enumerate(sorted(drows.donor.unique()))}
        pd.DataFrame({"anonymous_label": list(codes.values()), "donor_id": list(codes)}).to_csv(
            out / "donor_map_LOCAL_ONLY.csv", index=False)
        drows.assign(donor=drows.donor.map(codes)).to_csv(out / "donor_level_differences.csv", index=False)
    plan.drop(columns=["donor"]).to_csv(out / "plan_pairs.csv", index=False)

    pd.set_option("display.width", 200, "display.max_columns", 30)
    print("\n=== PRIMARY SPEC, primary gene set ===")
    t = table[(table.spec == pname) & (table.role == "primary")]
    print(t[["region", "contrast", "n_donors", "estimate", "ci95_lo", "ci95_hi", "set_level_p", "outcome"]]
          .to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    print("\n=== CONTROLS (primary spec) ===")
    t = table[(table.spec == pname) & (table.role != "primary")]
    print(t[["region", "contrast", "gene_set", "role", "set_genes_used", "estimate", "outcome"]]
          .to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    print("\nvalidity:", json.dumps(val))
    print(f"\nWrote {out}/results.json, results_table.csv, donor_level_differences.csv")


if __name__ == "__main__":
    main()
