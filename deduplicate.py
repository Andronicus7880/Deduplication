#!/usr/bin/env python3
"""
Deduplicate PubMed (MEDLINE/RIS), Scopus (RIS) and Web of Science (RIS) exports.

Usage:  python deduplicate.py pubmed.ris scopus.ris wos.ris [--outdir results]
Needs only the Python 3 standard library.
Writes: unique_records.csv and summary.txt
"""
import argparse, csv, difflib, re, unicodedata
from collections import Counter, defaultdict
from pathlib import Path

DOI_RE = re.compile(r"10\.\d{4,9}/[^\s\"<>;,\]\)]+", re.I)

# ---------- parsing ----------
def parse(text, medline):
    recs, cur, last = [], defaultdict(list), None
    tag = re.compile(r"^([A-Z]{2,4})\s*- ?(.*)$") if medline else re.compile(r"^([A-Z][A-Z0-9])  - ?(.*)$")
    for line in text.splitlines():          # splitlines also handles stray \r in WoS files
        m = tag.match(line)
        if medline and not line.strip():
            if cur: recs.append(dict(cur)); cur, last = defaultdict(list), None
            continue
        if m:
            t, v = m.group(1), m.group(2).strip()
            if not medline and t == "ER":
                if cur: recs.append(dict(cur))
                cur, last = defaultdict(list), None
                continue
            if medline and t == "PMID" and cur:
                recs.append(dict(cur)); cur = defaultdict(list)
            cur[t].append(v); last = t
        elif line.strip() and last and cur[last]:
            cur[last][-1] += " " + line.strip()
    if cur: recs.append(dict(cur))
    return recs

def get(r, *tags):
    for t in tags:
        if r.get(t): return r[t][0]
    return ""

def norm_doi(s):
    m = DOI_RE.search(s or "")
    return m.group(0).lower().rstrip(".") if m else ""

def year(s):
    m = re.search(r"(19|20)\d{2}", s or "")
    return int(m.group(0)) if m else None

def norm_title(t):
    t = re.sub(r"^\s*retracted\s*:\s*", "", t or "", flags=re.I)          # WoS prefix
    t = re.sub(r"\s*\(retracted (article|publication)[^)]*\)\s*$", "", t, flags=re.I)
    t = re.sub(r"<[^>]+>", " ", t)
    t = unicodedata.normalize("NFKD", t).encode("ascii", "ignore").decode()
    return re.sub(r"[^a-z0-9]+", " ", t.lower()).strip()

def surname(n):
    return re.sub(r"[^a-z]", "", (n or "").split(",")[0].lower())

def label(path):
    n = Path(path).name.lower()
    for k, v in (("pubmed", "PubMed"), ("medline", "PubMed"), ("scopus", "Scopus"), ("wos", "WoS"), ("savedrecs", "WoS")):
        if k in n: return v
    return Path(path).stem

def load(path):
    text = Path(path).read_bytes().decode("utf-8-sig", errors="replace")
    medline = any(l.startswith("PMID-") for l in text.splitlines()[:50])
    src, out = label(path), []
    for r in parse(text, medline):
        if medline:
            doi = next((norm_doi(v) for k in ("LID", "AID") for v in r.get(k, []) if "[doi]" in v.lower()), "")
            out.append(dict(source=src, title=get(r, "TI"), year=year(get(r, "DP")), doi=doi,
                            pmid=get(r, "PMID"), journal=get(r, "JT", "TA"), author=get(r, "FAU", "AU"),
                            abstract=" ".join(r.get("AB", []))))
        else:
            out.append(dict(source=src, title=get(r, "TI", "T1"), year=year(get(r, "PY", "Y1")),
                            doi=norm_doi(get(r, "DO", "DI")), pmid="", journal=get(r, "T2", "JO", "J2"),
                            author=get(r, "AU", "A1"), abstract=" ".join(r.get("AB", []))))
    return src, out

# ---------- deduplication ----------
def dedupe(recs, thr=0.93):
    p = list(range(len(recs)))
    def find(x):
        while p[x] != x: p[x] = p[p[x]]; x = p[x]
        return x
    def union(a, b):
        a, b = find(a), find(b)
        if a != b: p[b] = a
    close = lambda a, b: a is None or b is None or abs(a - b) <= 1

    # 1) same DOI, 2) same PMID
    for f in ("doi", "pmid"):
        seen = {}
        for i, r in enumerate(recs):
            if r[f]:
                if r[f] in seen: union(seen[r[f]], i)
                else: seen[r[f]] = i
    # 3) same normalised title, years within 1
    groups = defaultdict(list)
    for i, r in enumerate(recs):
        r["nt"] = norm_title(r["title"])
        if len(r["nt"]) >= 15: groups[r["nt"]].append(i)
    for g in groups.values():
        for a in g:
            for b in g:
                if a < b and close(recs[a]["year"], recs[b]["year"]): union(a, b)
    # 4) near-identical title; never merge two records with different DOIs
    dois = defaultdict(set)
    for i, r in enumerate(recs):
        if r["doi"]: dois[find(i)].add(r["doi"])
    reps = sorted({find(i) for i in range(len(recs))})
    reps = [i for i in reps if len(recs[i]["nt"]) >= 30]
    for ai, i in enumerate(reps):
        for j in reps[ai + 1:]:
            if find(i) == find(j) or not close(recs[i]["year"], recs[j]["year"]): continue
            a, b = recs[i]["nt"], recs[j]["nt"]
            if abs(len(a) - len(b)) > 0.15 * max(len(a), len(b)): continue
            da, db = dois[find(i)], dois[find(j)]
            if da and db and not (da & db): continue
            sm = difflib.SequenceMatcher(None, a, b)
            if sm.quick_ratio() >= thr and sm.ratio() >= thr:
                sa, sb = surname(recs[i]["author"]), surname(recs[j]["author"])
                if sa and sb and sa != sb: continue
                ra, rb = find(i), find(j)
                union(i, j); dois[find(i)] = dois[ra] | dois[rb]
    clusters = defaultdict(list)
    for i in range(len(recs)): clusters[find(i)].append(i)
    return list(clusters.values())

# ---------- main ----------
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+")
    ap.add_argument("--outdir", default="dedupe_output")
    ap.add_argument("--fuzzy", type=float, default=0.93)
    a = ap.parse_args()
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)

    recs, raw = [], Counter()
    for f in a.files:
        s, rows = load(f); raw[s] += len(rows); recs += rows
    clusters = dedupe(recs, a.fuzzy)
    srcs = sorted(raw)

    rows = []
    for c in clusters:
        m = [recs[i] for i in c]
        best = max(m, key=lambda r: (bool(r["doi"]), len(r["title"])))
        d = dict(title=re.sub(r"^\s*retracted\s*:\s*", "", best["title"], flags=re.I),
                 year=next((r["year"] for r in m if r["year"]), ""),
                 doi=next((r["doi"] for r in m if r["doi"]), ""),
                 pmid=next((r["pmid"] for r in m if r["pmid"]), ""),
                 journal=best["journal"], first_author=best["author"],
                 abstract=max((r["abstract"] for r in m), key=len))
        for s in srcs: d["in_" + s] = int(any(r["source"] == s for r in m))
        d["n_source_records"] = len(m)
        rows.append(d)
    with open(out / "unique_records.csv", "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    total = sum(raw.values())
    L = ["Records exported:"] + [f"  {s:<8} {raw[s]}" for s in srcs] + [f"  TOTAL    {total}", "",
         f"Unique papers after deduplication: {len(rows)}", f"Duplicates removed: {total - len(rows)}", "",
         "Overlap (unique papers found in):"]
    combo = Counter(tuple(s for s in srcs if r["in_" + s]) for r in rows)
    for k, v in sorted(combo.items(), key=lambda kv: (-len(kv[0]), -kv[1])):
        L.append(f"  {' + '.join(k):<26}{v}")
    (out / "summary.txt").write_text("\n".join(L), encoding="utf-8")
    print("\n".join(L)); print(f"\nSaved to {out.resolve()}")
