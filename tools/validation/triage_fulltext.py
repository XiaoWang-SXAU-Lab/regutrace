#!/usr/bin/env python3
"""Extract candidate evidence sentences for ATRM direct-binding pairs.

Reads cand_pmid_meta.json + atrm_direct_candidates_v1.tsv, downloads PMC
full text XML for available PMCIDs, and prints for each pair the sentences
that mention the target alias together with a binding-assay keyword or the
word promoter. Output is for manual reading, not an automatic verdict.
"""
import csv, json, os, re, sys, time, urllib.parse, urllib.request

for _s in (sys.stdout, sys.stderr):
    if hasattr(_s, "reconfigure"):
        _s.reconfigure(encoding="utf-8", errors="replace")

BASE = os.environ.get("ATRM_DATA_DIR", os.path.expanduser("~/Bio-info-PRJ/_rsWGCNA-local/external/atrm"))
FT_DIR = os.path.join(BASE, "fulltext")
# Connect directly (or through HTTP(S)_PROXY from the environment when set).
OPENER = urllib.request.build_opener()

METHOD = re.compile(
    r"EMSA|electrophoretic mobility|gel shift|gel mobility|yeast one-hybrid|Y1H|"
    r"chromatin immunoprecipitation|ChIP(?:-qPCR|-PCR|-chip|-seq)?|"
    r"DAP-seq|DNA affinity purification|pull-down|footprint|"
    r"transient (?:expression|transactivation)|dual-luciferase|luciferase reporter|"
    r"GUS (?:reporter|staining)|protoplast", re.I)
PROMOTER = re.compile(r"promoter|cis-element|cis-element|binding site|upstream region", re.I)


def fetch_pmc(pmcid):
    path = os.path.join(FT_DIR, pmcid + ".xml")
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        return open(path, encoding="utf-8", errors="ignore").read()
    urls = [
        f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML",
        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmcid[3:]}&rettype=xml",
    ]
    data = ""
    last_err = ""
    for url in urls:
        for attempt in range(2):
            try:
                data = OPENER.open(url, timeout=120).read().decode("utf-8", "ignore")
                if len(data) > 1000:
                    break
                last_err = f"short response {len(data)}"
            except Exception as e:
                last_err = str(e)[:60]
            data = ""
            time.sleep(1 + attempt)
        if data:
            break
    if not data:
        print(f"# fetch failed {pmcid}: {last_err}", file=sys.stderr)
        return ""
    open(path, "w", encoding="utf-8").write(data)
    return data


def plain(xml):
    xml = re.sub(r"<(ref-list|back|table-wrap|fig)[^>]*>.*?</\1>", " ", xml, flags=re.S)
    xml = re.sub(r"<title[^>]*>", "\n\n## ", xml)
    xml = re.sub(r"</(p|title|sec|caption)>", "\n", xml)
    txt = re.sub(r"<[^>]+>", " ", xml)
    txt = (txt.replace("&lt;", "<").replace("&gt;", ">").replace("&amp;", "&")
              .replace("&#x2019;", "'").replace("&quot;", '"'))
    return re.sub(r"[ \t]+", " ", txt)


def sentences(text):
    text = re.sub(r"\s*\n\s*", " ", text)
    parts = re.split(r"(?<=[.!?])\s+(?=[A-Z0-9(])", text)
    return [p.strip() for p in parts if 20 < len(p.strip()) < 1200]


def alias_re(alias):
    a = re.escape(alias)
    if len(alias) <= 3:
        return re.compile(rf"(?<![A-Za-z0-9]){a}(?![A-Za-z0-9])")
    return re.compile(rf"(?<![A-Za-z0-9]){a}(?![A-Za-z0-9])", re.I)


def main():
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    meta = json.load(open(os.path.join(BASE, "cand_pmid_meta.json")))
    rows = list(csv.DictReader(open(os.path.join(BASE, "atrm_direct_candidates_v1.tsv"), encoding="utf-8"), delimiter="\t"))
    counts = {}
    for r in rows:
        counts[r["tf_agi"]] = counts.get(r["tf_agi"], 0) + 1
    top = [tf for tf, _ in sorted(counts.items(), key=lambda x: -x[1])[:20]]
    pairs = [r for r in rows if r["tf_agi"] in top]
    if limit:
        pairs = pairs[:limit]
    os.makedirs(FT_DIR, exist_ok=True)
    cache = {}
    for i, r in enumerate(pairs, 1):
        pmids = [p for p in r["pmids"].split(";") if p]
        print(f"\n=== {r['tf_alias']} ({r['tf_agi']}) -> {r['target_alias']} ({r['target_agi']}) | {r['matched_method']} | {r['direction']}")
        found = False
        for pm in pmids:
            m = meta.get(pm) or {}
            pmcid = m.get("pmcid")
            if not pmcid:
                continue
            if pmcid not in cache:
                cache[pmcid] = plain(fetch_pmc(pmcid))
                time.sleep(0.3)
            text = cache[pmcid]
            if not text:
                continue
            sents = sentences(text)
            rx = alias_re(r["target_alias"])
            hits = [s for s in sents if rx.search(s) and (METHOD.search(s) or PROMOTER.search(s))]
            if not hits:
                hits = [s for s in sents if rx.search(s)][:2]
            if hits:
                found = True
                print(f"  PMID {pm} / {pmcid}")
                for s in hits[:4]:
                    print("   -", s[:400])
        if not found:
            have = [p for p in pmids if (meta.get(p) or {}).get("pmcid")]
            print(f"  no full text sentence (pmids={','.join(pmids)}; pmc={','.join(have) or 'none'})")


if __name__ == "__main__":
    main()
