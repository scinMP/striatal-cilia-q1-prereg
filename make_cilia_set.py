#!/usr/bin/env python3
"""
make_cilia_set.py -- build genes/cilia_primary.txt = SCGSv2 intersect CiliaCarta, harmonised to HGNC.

Easiest (what build_cilia_set.bat runs):   python make_cilia_set.py --auto
  Looks in this folder for the SCGSv2 and CiliaCarta supplements (.pdf, .xlsx, .csv), picks the gene
  column itself (the one whose entries best match HGNC), and reports what it chose. No editing needed.

Step 1 (look at a supplementary file):   python make_cilia_set.py --inspect FILE [--sheet NAME]
Step 2 (build the set):
  python make_cilia_set.py --scgs FILE --scgs-col COLUMN [--scgs-sheet NAME]
                           --carta FILE --carta-col COLUMN [--carta-sheet NAME]
                           [--hgnc hgnc_complete_set.txt] [--out genes/cilia_primary.txt]

Every gene token in each list is mapped to an HGNC ID: approved symbol, else Ensembl gene ID, else a
UNIQUE previous symbol, else a UNIQUE alias. Ambiguous or unmapped tokens are reported and left out;
nothing is guessed. The lists are intersected on HGNC ID and written as approved symbols.
Tokens that look like Excel-mangled dates (e.g. 1-Sep for SEPT1) are reported as unmapped.
The HGNC file is downloaded from the official bucket if it is not already present, and its SHA256
and the download date are written into the output header so the set can be reproduced.
"""
import argparse
import csv
import datetime
import hashlib
import re
import sys
import urllib.request
from pathlib import Path

import pandas as pd

HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
DATE_RE = re.compile(r"^\d{1,2}-(jan|feb|mar|apr|may|jun|jul|aug|sep|oct|nov|dec)$", re.I)
SANITY = ["IFT88", "IFT140", "BBS1", "ARL13B", "CEP290", "KIF3A"]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def load_hgnc(path):
    sym, prev, alias, ens, ids = {}, {}, {}, {}, {}
    with open(path, newline="", encoding="utf-8") as f:
        r = csv.DictReader(f, delimiter="\t")
        need = {"hgnc_id", "symbol", "status", "alias_symbol", "prev_symbol", "ensembl_gene_id"}
        if not need <= set(r.fieldnames or []):
            sys.exit(f"{path}: missing HGNC columns {sorted(need - set(r.fieldnames or []))}")
        for row in r:
            if row["status"] != "Approved":
                continue
            hid, s = row["hgnc_id"], row["symbol"]
            ids[hid] = s
            sym[s.upper()] = hid
            if row["ensembl_gene_id"]:
                ens[row["ensembl_gene_id"].upper()] = hid
            for d, col in ((prev, "prev_symbol"), (alias, "alias_symbol")):
                for t in row[col].replace('"', "").split("|"):
                    t = t.strip().upper()
                    if t:
                        d.setdefault(t, set()).add(hid)
    return sym, prev, alias, ens, ids


def read_table(path, sheet=None):
    p = Path(path)
    if p.suffix.lower() in (".xlsx", ".xls", ".xlsm"):
        return pd.read_excel(p, sheet_name=sheet if sheet is not None else 0, dtype=str)
    return pd.read_csv(p, sep=None, engine="python", dtype=str)


def inspect(path, sheet):
    p = Path(path)
    if p.suffix.lower() in (".xlsx", ".xls", ".xlsm"):
        xl = pd.ExcelFile(p)
        print("sheets:", xl.sheet_names)
        names = [sheet] if sheet else xl.sheet_names
        for n in names:
            df = pd.read_excel(p, sheet_name=n, dtype=str)
            print(f"\n--- sheet '{n}': {len(df)} rows; columns: {list(df.columns)}")
            print(df.head(5).to_string())
    else:
        df = read_table(p)
        print(f"{len(df)} rows; columns: {list(df.columns)}")
        print(df.head(5).to_string())


def tokens_from(path, col, sheet):
    df = read_table(path, sheet)
    if col not in df.columns:
        sys.exit(f"{path}: column '{col}' not found. Columns: {list(df.columns)}")
    out = []
    for v in df[col].dropna().astype(str):
        out += [t for t in re.split(r"[;,/|\s]+", v.strip()) if t]
    return out


def harmonise(tokens, hg):
    sym, prev, alias, ens, ids = hg
    mapped, how, bad = {}, {"approved": 0, "ensembl": 0, "previous": 0, "alias": 0}, {"ambiguous": [], "unmapped": []}
    for t in dict.fromkeys(tokens):
        u = t.upper()
        if DATE_RE.match(t):
            bad["unmapped"].append(f"{t} (looks like an Excel-mangled date)")
        elif u in sym:
            mapped[t] = sym[u]; how["approved"] += 1
        elif u in ens:
            mapped[t] = ens[u]; how["ensembl"] += 1
        elif u in prev and len(prev[u]) == 1:
            mapped[t] = next(iter(prev[u])); how["previous"] += 1
        elif u in alias and len(alias[u]) == 1:
            mapped[t] = next(iter(alias[u])); how["alias"] += 1
        elif u in prev or u in alias:
            bad["ambiguous"].append(t)
        else:
            bad["unmapped"].append(t)
    return mapped, how, bad


def pdf_tokens(path, hg):
    """Gene tokens from a table printed in a PDF: Ensembl gene IDs first, else line-initial approved symbols."""
    try:
        from pypdf import PdfReader
    except ImportError:
        sys.exit("pypdf is needed to read PDFs:  python -m pip install pypdf")
    text = "\n".join((pg.extract_text() or "") for pg in PdfReader(str(path)).pages)
    ens_ids = list(dict.fromkeys(re.findall(r"ENSG\d{11}", text)))
    if len(ens_ids) >= 100:
        return ens_ids, "Ensembl IDs found in PDF text"
    sym = hg[0]
    first = []
    for line in text.splitlines():
        t = line.strip().split(" ")[0] if line.strip() else ""
        if t.upper() in sym and len(t) > 1:
            first.append(t)
    return first, "line-initial approved symbols (fewer than 100 Ensembl IDs in PDF text)"


def best_column(path, hg):
    """(tokens, description) for the table column whose entries best match HGNC approved symbols / Ensembl IDs."""
    sym, _, _, ens, _ = hg
    p = Path(path)
    if p.suffix.lower() == ".pdf":
        toks, how = pdf_tokens(p, hg)
        return toks, f"{p.name}: {how}"
    frames = []
    if p.suffix.lower() in (".xlsx", ".xls", ".xlsm"):
        for n in pd.ExcelFile(p).sheet_names:
            frames.append((n, pd.read_excel(p, sheet_name=n, dtype=str)))
    else:
        frames.append((None, read_table(p)))
    best = (0, None, None, None)
    for n, df in frames:
        for c in df.columns:
            toks = []
            for v in df[c].dropna().astype(str):
                toks += [t for t in re.split(r"[;,/|\s]+", v.strip()) if t]
            hit = len({t.upper() for t in toks if t.upper() in sym or t.upper() in ens})
            if hit > best[0] and hit >= 0.5 * max(1, len(set(toks))):
                best = (hit, toks, c, n)
    if best[1] is None:
        sys.exit(f"{p.name}: no column looks like a gene list (no column is >=50% HGNC symbols or Ensembl IDs). "
                 f"Run  python make_cilia_set.py --inspect {p.name}  and send me the output.")
    return best[1], f"{p.name}: sheet {best[3]!r} column {best[2]!r} ({best[0]} entries match HGNC symbols/Ensembl IDs)"


def pick_file(kind, hg, patterns):
    """Among candidate files in this folder, take the one with the most recognised genes."""
    seen, cands = set(), []
    for pat in patterns:
        for f in sorted(Path(".").glob(pat)):
            if f.name not in seen and f.suffix.lower() in (".pdf", ".xlsx", ".xls", ".xlsm", ".csv", ".tsv", ".txt") \
                    and not f.name.startswith(("hgnc_", "cilia_primary")):
                seen.add(f.name); cands.append(f)
    if not cands:
        sys.exit(f"No {kind} supplement found in {Path('.').resolve()}. Expected a file whose name contains one of: {patterns}.")
    scored = []
    for f in cands:
        try:
            toks, desc = best_column(f, hg)
            scored.append((len(set(toks)), f, toks, desc))
        except SystemExit:
            continue
    if not scored:
        sys.exit(f"Found {[f.name for f in cands]} for {kind} but none contains a recognisable gene list.")
    scored.sort(key=lambda x: -x[0])
    n, f, toks, desc = scored[0]
    others = ", ".join(f"{s[1].name} ({s[0]})" for s in scored[1:])
    return f, toks, desc + (f"; other candidates looked at: {others}" if others else "")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inspect")
    ap.add_argument("--auto", action="store_true", help="find the two supplements in this folder and choose columns automatically")
    ap.add_argument("--sheet")
    ap.add_argument("--scgs"); ap.add_argument("--scgs-col"); ap.add_argument("--scgs-sheet")
    ap.add_argument("--carta"); ap.add_argument("--carta-col"); ap.add_argument("--carta-sheet")
    ap.add_argument("--hgnc", default="hgnc_complete_set.txt")
    ap.add_argument("--out", default="genes/cilia_primary.txt")
    a = ap.parse_args()
    if a.inspect:
        return inspect(a.inspect, a.sheet)
    if not a.auto and not (a.scgs and a.scgs_col and a.carta and a.carta_col):
        sys.exit("run with --auto, or give --scgs/--scgs-col and --carta/--carta-col (or use --inspect FILE first)")
    hg_path = Path(a.hgnc)
    if not hg_path.exists():
        print("downloading HGNC complete set ...")
        urllib.request.urlretrieve(HGNC_URL, hg_path)
    downloaded = datetime.date.fromtimestamp(hg_path.stat().st_mtime).isoformat()
    hg = load_hgnc(hg_path)
    res = {}
    lines = []
    src = {}
    if a.auto:
        f1, t1, d1 = pick_file("SCGSv2", hg, ["*s001*", "*s002*", "*scgs*", "*SCGS*", "*mbc*", "*br13*", "*Vasquez*"])
        f2, t2, d2 = pick_file("CiliaCarta", hg, ["*0216705*", "*ciliacarta*", "*CiliaCarta*", "*s014*", "*S3*", "*carta*"])
        if f1.resolve() == f2.resolve():
            sys.exit(f"Both lists resolved to the same file ({f1.name}); check which supplement is which.")
        src = {"SCGSv2": (f1, t1, d1), "CiliaCarta": (f2, t2, d2)}
        print("SCGSv2 input :", d1); print("CiliaCarta input:", d2)
    for name, path, col, sheet in (("SCGSv2", a.scgs, a.scgs_col, a.scgs_sheet),
                                   ("CiliaCarta", a.carta, a.carta_col, a.carta_sheet)):
        if a.auto:
            path, toks, desc = src[name]
            col = "auto"
            if name == "SCGSv2": a.scgs = str(path); a.scgs_col = "auto-detected"
            else: a.carta = str(path); a.carta_col = "auto-detected"
        else:
            toks = tokens_from(path, col, sheet)
        mapped, how, bad = harmonise(toks, hg)
        res[name] = set(mapped.values())
        lines.append(f"{name}: {len(set(toks))} distinct tokens -> {len(res[name])} HGNC genes "
                     f"(approved {how['approved']}, ensembl {how['ensembl']}, previous {how['previous']}, "
                     f"alias {how['alias']}); ambiguous {len(bad['ambiguous'])}; unmapped {len(bad['unmapped'])}")
        exp = {"SCGSv2": (600, 800), "CiliaCarta": (850, 1050)}[name]
        if not (exp[0] <= len(res[name]) <= exp[1]):
            lines.append(f"  WARNING {name}: {len(res[name])} genes; the paper reports about {'686' if name == 'SCGSv2' else '956'}. "
                         f"Check that the right file/column was chosen before using this set.")
        for k in ("ambiguous", "unmapped"):
            if bad[k]:
                lines.append(f"  {name} {k}: " + ", ".join(bad[k]))
    both = sorted(res["SCGSv2"] & res["CiliaCarta"])
    symbols = sorted(hg[4][h] for h in both)
    lines.append(f"intersection: {len(symbols)} genes (SCGSv2 only {len(res['SCGSv2'] - res['CiliaCarta'])}, "
                 f"CiliaCarta only {len(res['CiliaCarta'] - res['SCGSv2'])})")
    lines.append("sanity (expected in both lists): " + ", ".join(f"{g}={'yes' if g in symbols else 'NO'}" for g in SANITY))
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    head = ["# Primary-cilium gene set = SCGSv2 intersect CiliaCarta, harmonised to HGNC approved symbols",
            f"# built {datetime.date.today().isoformat()} by make_cilia_set.py (sha256 {sha256(__file__)[:16]})",
            f"# HGNC complete set file dated {downloaded}, sha256 {sha256(hg_path)[:16]}",
            f"# SCGSv2 input {Path(a.scgs).name} column {a.scgs_col} sha256 {sha256(a.scgs)[:16]}",
            f"# CiliaCarta input {Path(a.carta).name} column {a.carta_col} sha256 {sha256(a.carta)[:16]}"]
    out.write_text("\n".join(head + symbols) + "\n")
    rep = out.with_suffix(".report.txt")
    rep.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\nwrote {out} ({len(symbols)} genes) and {rep}")


if __name__ == "__main__":
    main()
