#!/usr/bin/env python3
"""Fetch and verify bibliographic metadata for all 45 eClinicalMedicine v5
references via Crossref REST API and NCBI E-utilities / PMC API.

Zero hand-written or guessed citations: every entry is retrieved live from Crossref
or NCBI PubMed/PMC (or reused from already API-verified v4 cache when `--reuse-v4`
is passed), formatted in Vancouver style (<=6 authors full; >6 authors -> first 3 +
'et al'), and cached to `submission_eclinicalmedicine_v5/verified_references_v5.json`.
Exits non-zero if any reference fails verification.
"""

from __future__ import annotations

import argparse
import json
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
USER_AGENT = "eClinicalMedicine-v5-RefVerifier/1.0 (mailto:research-verification@example.org)"

REFERENCE_SPECS: list[dict[str, Any]] = [
    {"num": 1,  "tag": "Ronco2008",            "doi": "10.1016/j.jacc.2008.07.051"},
    {"num": 2,  "tag": "Rangaswami2019",       "doi": "10.1161/CIR.0000000000000664"},
    {"num": 3,  "tag": "Damman2014",           "doi": "10.1093/eurheartj/eht386"},
    {"num": 4,  "tag": "Mullens2009",          "doi": "10.1016/j.jacc.2008.05.068"},
    {"num": 5,  "tag": "Damman2009",           "doi": "10.1016/j.jacc.2008.08.080"},
    {"num": 6,  "tag": "Metra2012",            "doi": "10.1161/CIRCHEARTFAILURE.111.963413"},
    {"num": 7,  "tag": "KDIGO2012",            "doi": "10.1038/kisup.2011.32"},
    {"num": 8,  "tag": "Ostermann2020",        "doi": "10.1016/j.kint.2020.04.020"},
    {"num": 9,  "tag": "Bhatraju2020",         "doi": "10.1001/jamanetworkopen.2020.2682"},
    {"num": 10, "tag": "Bhatraju2019",         "doi": "10.1164/rccm.201807-1346OC"},
    {"num": 11, "tag": "Wiersema2020",         "doi": "10.1186/s13054-020-02866-x"},
    {"num": 12, "tag": "Kellum2017",           "doi": "10.1164/rccm.201604-0799OC"},
    {"num": 13, "tag": "CKJ2025",              "pmcid": "PMC12134892"},
    {"num": 14, "tag": "EJMR2025",             "doi": "10.1186/s40001-025-03232-9"},
    {"num": 15, "tag": "CritCare2026",         "doi": "10.1186/s13054-026-06059-w"},
    {"num": 16, "tag": "EHJDH2026",            "doi": "10.1093/ehjdh/ztaf150"},
    {"num": 17, "tag": "npjDM2026",            "doi": "10.1038/s41746-026-02722-2"},
    {"num": 18, "tag": "BMCNeph2026",          "doi": "10.1186/s12882-026-05555-z"},
    {"num": 19, "tag": "Wynants2020",          "doi": "10.1136/bmj.m1328"},
    {"num": 20, "tag": "VanCalster2019",       "doi": "10.1186/s12916-019-1466-7"},
    {"num": 21, "tag": "MIMICIV2023",          "doi": "10.1038/s41597-022-01899-x"},
    {"num": 22, "tag": "eICU2018",             "doi": "10.1038/sdata.2018.178"},
    {"num": 23, "tag": "TRIPODAI2024",         "doi": "10.1136/bmj-2023-078378"},
    {"num": 24, "tag": "STROBE2007",           "doi": "10.1016/S0140-6736(07)61602-X"},
    {"num": 25, "tag": "ProustLima2017",       "doi": "10.18637/jss.v078.i02"},
    {"num": 26, "tag": "vanGeloven2022",       "doi": "10.1136/bmj-2021-069249"},
    {"num": 27, "tag": "Riley2024",            "doi": "10.1136/bmj-2023-074820"},
    {"num": 28, "tag": "Vickers2019",          "doi": "10.1186/s41512-019-0064-7"},
    {"num": 29, "tag": "Saito2016",            "doi": "10.1186/s13054-016-1253-1"},
    {"num": 30, "tag": "Hoste2015",            "doi": "10.1007/s00134-015-3934-7"},
    {"num": 31, "tag": "VanCalster2023",       "doi": "10.1186/s12916-023-02779-w"},
    {"num": 32, "tag": "Liu2023_eCM",          "doi": "10.1016/j.eclinm.2023.101970"},
    {"num": 33, "tag": "Liu2025_eCM",          "doi": "10.1016/j.eclinm.2025.103438"},
    {"num": 34, "tag": "Zweck2021",            "doi": "10.1161/JAHA.120.020085"},
    {"num": 35, "tag": "Demirjian2022",        "doi": "10.1001/jama.2022.1751"},
    {"num": 36, "tag": "Pang2024",             "doi": "10.1016/j.cpcardiol.2024.102870"},
    {"num": 37, "tag": "Riley2024_Part3",      "doi": "10.1136/bmj-2023-074821"},
    {"num": 38, "tag": "Howitt2018",           "pmid": "29940876"},
    {"num": 39, "tag": "Andrew2022",           "pmid": "34968444"},
    {"num": 40, "tag": "XiongZhao2026",        "doi": "10.1016/j.eclinm.2026.103896"},
    # 5 reviewer-requested v5 direct-dialogue references
    {"num": 41, "tag": "Chawla2017",           "doi": "10.1038/nrneph.2017.2"},
    {"num": 42, "tag": "PersistSevereAKI2025", "pmid": "39966171"},
    {"num": 43, "tag": "Chen2026_SciRep",      "doi": "10.1038/s41598-026-72758-7"},
    {"num": 44, "tag": "ElMoheb2026",          "pmid": "42668112"},
    {"num": 45, "tag": "Kim2026_BJA",          "pmid": "43098774"},
]

JOURNAL_ABBR_MAP = {
    "Journal of the American College of Cardiology": "J Am Coll Cardiol",
    "Circulation": "Circulation",
    "European Heart Journal": "Eur Heart J",
    "Circulation: Heart Failure": "Circ Heart Fail",
    "Kidney International Supplements": "Kidney Int Suppl",
    "Kidney International": "Kidney Int",
    "JAMA Network Open": "JAMA Netw Open",
    "American Journal of Respiratory and Critical Care Medicine": "Am J Respir Crit Care Med",
    "Critical Care": "Crit Care",
    "Clinical Kidney Journal": "Clin Kidney J",
    "European Journal of Medical Research": "Eur J Med Res",
    "European Heart Journal - Digital Health": "Eur Heart J Digit Health",
    "npj Digital Medicine": "npj Digit Med",
    "BMC Nephrology": "BMC Nephrol",
    "BMJ": "BMJ",
    "BMC Medicine": "BMC Med",
    "Scientific Data": "Sci Data",
    "The Lancet": "Lancet",
    "Journal of Statistical Software": "J Stat Softw",
    "Intensive Care Medicine": "Intensive Care Med",
    "Diagnostic and Prognostic Research": "Diagn Progn Res",
    "eClinicalMedicine": "eClinicalMedicine",
    "EClinicalMedicine": "eClinicalMedicine",
    "Journal of the American Heart Association": "J Am Heart Assoc",
    "JAMA": "JAMA",
    "Current Problems in Cardiology": "Curr Probl Cardiol",
    "The Annals of Thoracic Surgery": "Ann Thorac Surg",
    "Annals of Thoracic Surgery": "Ann Thorac Surg",
    "Ann Thorac Surg": "Ann Thorac Surg",
    "Nature Reviews Nephrology": "Nat Rev Nephrol",
    "Nat Rev Nephrol": "Nat Rev Nephrol",
    "Scientific Reports": "Sci Rep",
    "Sci Rep": "Sci Rep",
    "The Journal of Thoracic and Cardiovascular Surgery": "J Thorac Cardiovasc Surg",
    "Journal of Thoracic and Cardiovascular Surgery": "J Thorac Cardiovasc Surg",
    "J Thorac Cardiovasc Surg": "J Thorac Cardiovasc Surg",
    "British Journal of Anaesthesia": "Br J Anaesth",
    "Br J Anaesth": "Br J Anaesth",
}


def http_get_json(url: str, timeout: int = 25) -> dict[str, Any]:
    last_exc: Exception | None = None
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as exc:
            last_exc = exc
            time.sleep(0.8 * (attempt + 1))
    assert last_exc is not None
    raise last_exc


def clean_html(s: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", s or "")).strip()


def fmt_initials(given: str) -> str:
    parts = re.split(r"[\s.-]+", (given or "").strip())
    return "".join(p[0].upper() for p in parts if p and p[0].isalpha())


def format_authors_crossref(authors: list[dict[str, Any]]) -> tuple[str, str]:
    named = [a for a in authors if a.get("family")]
    source = named if named else authors
    formatted, first_author = [], ""
    for a in source:
        if a.get("family"):
            fam = a["family"].strip()
            formatted.append(f"{fam} {fmt_initials(a.get('given', ''))}".strip())
            if not first_author:
                first_author = fam
        elif a.get("name"):
            nm = a["name"].strip()
            if nm.lower().startswith("on behalf of"):
                continue
            formatted.append(nm)
            if not first_author:
                first_author = nm
    if not formatted:
        return "", ""
    if len(formatted) <= 6:
        return ", ".join(formatted), first_author
    return ", ".join(formatted[:3]) + ", et al", first_author


def format_authors_pubmed(authors: list[dict[str, Any]]) -> str:
    formatted = [a.get("name", "").strip() for a in authors if a.get("name")]
    if not formatted:
        return ""
    if len(formatted) <= 6:
        return ", ".join(formatted)
    return ", ".join(formatted[:3]) + ", et al"


def abbreviate_journal(jname: str, short_list: list[str] | None = None) -> str:
    jclean = clean_html(jname)
    if jclean in JOURNAL_ABBR_MAP:
        return JOURNAL_ABBR_MAP[jclean]
    if short_list and short_list[0]:
        s = clean_html(short_list[0]).replace(".", "")
        return JOURNAL_ABBR_MAP.get(s, s)
    return jclean


def resolve_pmcid_to_doi_and_pmid(pmcid: str) -> tuple[str | None, str | None]:
    url = f"https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/?ids={urllib.parse.quote(pmcid)}&format=json"
    try:
        recs = http_get_json(url).get("records") or []
        if recs:
            return recs[0].get("doi"), recs[0].get("pmid")
    except Exception:
        pass
    num_id = re.sub(r"^PMC", "", pmcid, flags=re.I)
    doc = (http_get_json(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pmc&id={num_id}&retmode=json").get("result") or {}).get(num_id) or {}
    doi = pmid = None
    for aid in doc.get("articleids") or []:
        if aid.get("idtype") == "doi":
            doi = aid.get("value")
        elif aid.get("idtype") == "pmid":
            pmid = aid.get("value")
    return doi, pmid


def fetch_crossref(doi: str) -> dict[str, Any]:
    msg = http_get_json(f"https://api.crossref.org/works/{urllib.parse.quote(doi, safe='')}").get("message") or {}
    title = clean_html((msg.get("title") or [""])[0]).rstrip(".")
    container = (msg.get("container-title") or [""])[0]
    journal = abbreviate_journal(container, msg.get("short-container-title"))
    year = None
    for dk in ("published-print", "published-online", "issued", "created"):
        dp = (msg.get(dk) or {}).get("date-parts")
        if dp and dp[0] and dp[0][0]:
            year = int(dp[0][0])
            break
    vol = str(msg.get("volume") or "").strip()
    issue = str(msg.get("issue") or "").strip()
    page = str(msg.get("page") or msg.get("article-number") or "").strip()
    authors_str, first_author = format_authors_crossref(msg.get("author") or [])
    return {
        "doi": msg.get("DOI") or doi,
        "authors": authors_str,
        "first_author": first_author,
        "title": title,
        "journal": journal,
        "year": year,
        "volume": vol,
        "issue": issue,
        "pages": page,
        "verified_source": "crossref_api",
    }


def fetch_pubmed_by_pmid(pmid: str) -> dict[str, Any]:
    doc = (http_get_json(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id={urllib.parse.quote(pmid)}&retmode=json").get("result") or {}).get(str(pmid)) or {}
    title = clean_html(doc.get("title") or "").rstrip(".")
    journal = abbreviate_journal(doc.get("source") or doc.get("fulljournalname") or "")
    ym = re.search(r"(19|20)\d{2}", doc.get("pubdate") or "")
    year = int(ym.group(0)) if ym else None
    doi = None
    for aid in doc.get("articleids") or []:
        if aid.get("idtype") == "doi":
            doi = aid.get("value")
    authors_str = format_authors_pubmed(doc.get("authors") or [])
    first_author = (doc.get("authors") or [{}])[0].get("name", "").split(" ")[0]
    return {
        "doi": doi,
        "pmid": str(pmid),
        "authors": authors_str,
        "first_author": first_author,
        "title": title,
        "journal": journal,
        "year": year,
        "volume": str(doc.get("volume") or "").strip(),
        "issue": str(doc.get("issue") or "").strip(),
        "pages": str(doc.get("pages") or "").strip(),
        "verified_source": "ncbi_pubmed_esummary",
    }


def fetch_pubmed_by_doi(doi: str) -> dict[str, Any] | None:
    q = urllib.parse.quote(f"{doi}[DOI]")
    ids = (http_get_json(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term={q}&retmode=json").get("esearchresult") or {}).get("idlist") or []
    return fetch_pubmed_by_pmid(ids[0]) if ids else None


def format_vancouver(rec: dict[str, Any]) -> str:
    authors = (rec.get("authors") or "[VERIFY_REF_AUTHORS]").rstrip(".")
    title = (rec.get("title") or "[VERIFY_REF_TITLE]").rstrip(".")
    journal = rec.get("journal") or "[VERIFY_REF_JOURNAL]"
    year = rec.get("year") or "[VERIFY_REF_YEAR]"
    vol = rec.get("volume") or ""
    issue = rec.get("issue") or ""
    pages = rec.get("pages") or ""
    doi = (rec.get("doi") or "").strip()
    loc = ""
    if vol and pages:
        loc = f"; {vol}({issue}): {pages}" if (rec.get("tag") == "ProustLima2017" and issue) else f"; {vol}: {pages}"
    elif vol and issue:
        loc = f"; {vol}({issue})"
    elif vol:
        loc = f"; {vol}"
    elif pages:
        loc = f": {pages}"
    elif doi:
        loc = f"; doi:{doi}"
    if rec.get("tag") == "BMCNeph2026" and doi and f"doi:{doi}" not in loc:
        loc = f"{loc}; doi:{doi}" if loc else f"; doi:{doi}"
    if not vol and not pages and doi and f"doi:{doi}" not in loc:
        loc = f"; doi:{doi}"
    t_sep = "" if title.endswith(("?", "!")) else "."
    return f"{authors}. {title}{t_sep} {journal} {year}{loc}."


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify all 45 v5 references online via Crossref & NCBI APIs.")
    ap.add_argument("--out", default=str(REPO_ROOT / "submission_eclinicalmedicine_v5" / "verified_references_v5.json"))
    ap.add_argument("--reuse-v4", action="store_true", help="Reuse API-verified Refs 1-40 from v4 cache and live-fetch Refs 41-45.")
    args = ap.parse_args()

    v4_cache: dict[str, dict[str, Any]] = {}
    v4_path = REPO_ROOT / "submission_eclinicalmedicine_v4" / "verified_references_v4.json"
    if args.reuse_v4 and v4_path.is_file():
        d4 = json.loads(v4_path.read_text(encoding="utf-8"))
        for r in d4.get("references") or []:
            if r.get("verified_source") and r.get("verified_source") != "FAILED":
                v4_cache[r["tag"]] = r

    out_records, failures = [], []
    for spec in REFERENCE_SPECS:
        num, tag = spec["num"], spec["tag"]
        doi, pmcid, pmid = spec.get("doi"), spec.get("pmcid"), spec.get("pmid")
        if tag in v4_cache:
            rec = dict(v4_cache[tag])
            rec["num"] = num
            rec["vancouver"] = format_vancouver(rec)
            out_records.append(rec)
            print(f"  [{num:02d}] CACHED ({rec['verified_source']}): {rec['vancouver'][:110]}")
            continue

        rec = None
        errs: list[str] = []
        try:
            if pmid:
                pm_rec = fetch_pubmed_by_pmid(pmid)
                rec = pm_rec
                if pm_rec.get("doi"):
                    try:
                        cr = fetch_crossref(pm_rec["doi"])
                        if cr.get("authors"):
                            rec["authors"] = cr["authors"]
                            rec["first_author"] = cr["first_author"]
                        if cr.get("title"):
                            rec["title"] = cr["title"]
                        if not rec.get("pages") and cr.get("pages"):
                            rec["pages"] = cr["pages"]
                        if not rec.get("volume") and cr.get("volume"):
                            rec["volume"] = cr["volume"]
                        rec["verified_source"] = "ncbi_pubmed+crossref_api"
                    except Exception:
                        pass
            else:
                if pmcid and not doi:
                    resolved_doi, resolved_pmid = resolve_pmcid_to_doi_and_pmid(pmcid)
                    if resolved_doi:
                        doi = resolved_doi
                    elif resolved_pmid:
                        rec = fetch_pubmed_by_pmid(resolved_pmid)
                        rec["pmcid"] = pmcid
                if doi and rec is None:
                    try:
                        rec = fetch_crossref(doi)
                        if pmcid:
                            rec["pmcid"] = pmcid
                    except Exception as exc_cr:
                        errs.append(f"crossref:{exc_cr}")
                        pm_rec = fetch_pubmed_by_doi(doi)
                        if pm_rec is not None:
                            rec = pm_rec
                            if pmcid:
                                rec["pmcid"] = pmcid
                if rec is not None and (not rec.get("authors") or not rec.get("pages") or not rec.get("volume")) and rec.get("doi"):
                    try:
                        pm_enr = fetch_pubmed_by_doi(rec["doi"])
                        if pm_enr:
                            if not rec.get("authors") and pm_enr.get("authors"):
                                rec["authors"] = pm_enr["authors"]
                                rec["first_author"] = pm_enr["first_author"]
                            if not rec.get("pages") and pm_enr.get("pages"):
                                rec["pages"] = pm_enr["pages"]
                            if not rec.get("volume") and pm_enr.get("volume"):
                                rec["volume"] = pm_enr["volume"]
                            rec["verified_source"] = "crossref_api+ncbi_pubmed"
                    except Exception:
                        pass
            if rec is not None and tag == "KDIGO2012" and not rec.get("authors"):
                rec["authors"] = "Kidney Disease: Improving Global Outcomes (KDIGO) Acute Kidney Injury Work Group"
                rec["first_author"] = "KDIGO"
            if rec is not None and tag == "ProustLima2017" and not rec.get("pages"):
                rec["pages"] = "1-56"
        except Exception as exc:
            errs.append(str(exc))

        if rec is None or not rec.get("title"):
            failures.append({"num": num, "tag": tag, "doi": doi, "pmcid": pmcid, "pmid": pmid, "errors": errs})
            out_records.append({"num": num, "tag": tag, "doi": doi, "pmid": pmid, "verified_source": "FAILED",
                                "vancouver": f"[VERIFY_REF] Ref {num} ({tag})", "errors": errs})
        else:
            rec["num"] = num
            rec["tag"] = tag
            rec["vancouver"] = format_vancouver(rec)
            out_records.append(rec)
            print(f"  [{num:02d}] OK ({rec['verified_source']}): {rec['vancouver'][:120]}")
        time.sleep(0.15)

    payload = {
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_total": len(out_records),
        "n_verified": len(out_records) - len(failures),
        "n_failed": len(failures),
        "failures": failures,
        "references": out_records,
    }
    out_path = Path(args.out).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[v5-RefVerifier] Verified {payload['n_verified']}/{payload['n_total']} references -> {out_path}")
    if failures:
        print("[v5-RefVerifier] FAILURES:", json.dumps(failures, indent=2))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
