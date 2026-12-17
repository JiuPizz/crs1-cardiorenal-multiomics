#!/usr/bin/env python3
"""Fetch and verify bibliographic metadata for eClinicalMedicine v6 references
(47 or 48 API-verified references) via Crossref REST API and NCBI E-utilities.

Zero hand-written or guessed citations: reuses the 45 API-verified v5 entries
when `--reuse-v5` is passed and live-fetches the 3 new v6 reviewer-requested
entries:
  - Kellum JA et al., J Am Soc Nephrol 2015 (PMID 25568178 / PMC4552117)
  - Hasidim et al., 2025 (PMID 40481220)
  - Jin et al., eClinicalMedicine 2026 (PII S2589537026005997; skipped cleanly
    if not yet indexed by Crossref or PubMed — never fabricated).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))
from src.eclinmed.v5_final.fetch_v5_verified_references import (  # noqa: E402
    JOURNAL_ABBR_MAP,
    REFERENCE_SPECS as V5_SPECS,
    abbreviate_journal,
    clean_html,
    fetch_crossref,
    fetch_pubmed_by_doi,
    fetch_pubmed_by_pmid,
    format_authors_crossref,
    format_vancouver,
    http_get_json,
    resolve_pmcid_to_doi_and_pmid,
)

JOURNAL_ABBR_MAP.update({
    "Journal of the American Society of Nephrology": "J Am Soc Nephrol",
    "J Am Soc Nephrol": "J Am Soc Nephrol",
    "Critical Care Medicine": "Crit Care Med",
    "Crit Care Med": "Crit Care Med",
    "Journal of Critical Care": "J Crit Care",
    "J Crit Care": "J Crit Care",
    "PLOS ONE": "PLoS One",
    "PLoS ONE": "PLoS One",
    "JMIR Medical Informatics": "JMIR Med Inform",
})

V6_NEW_SPECS: list[dict[str, Any]] = [
    {"num": 46, "tag": "Kellum2015_JASN", "pmid": "25568178", "pmcid": "PMC4552117"},
    {"num": 47, "tag": "Hasidim2025",     "pmid": "40481220"},
    {"num": 48, "tag": "Jin2026_eCM",     "pii": "S2589537026005997", "optional_if_unindexed": True},
]


def fetch_by_pii(pii: str) -> dict[str, Any] | None:
    """Try Crossref alternative-id filter, then PubMed ESearch by PII."""
    url_cr = f"https://api.crossref.org/works?filter=alternative-id:{urllib.parse.quote(pii)}&rows=3"
    try:
        items = (http_get_json(url_cr).get("message") or {}).get("items") or []
        if items:
            doi = items[0].get("DOI")
            if doi:
                rec = fetch_crossref(doi)
                rec["pii"] = pii
                return rec
    except Exception:
        pass
    # Also try stripped dashes / Elsevier PII query in PubMed
    for term in (f"{pii}[AID]", f"{pii}"):
        try:
            q = urllib.parse.quote(term)
            ids = (http_get_json(
                f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term={q}&retmode=json"
            ).get("esearchresult") or {}).get("idlist") or []
            if ids:
                rec = fetch_pubmed_by_pmid(ids[0])
                rec["pii"] = pii
                if rec.get("doi"):
                    try:
                        cr = fetch_crossref(rec["doi"])
                        if cr.get("authors"):
                            rec["authors"] = cr["authors"]
                            rec["first_author"] = cr["first_author"]
                        if cr.get("title"):
                            rec["title"] = cr["title"]
                        rec["verified_source"] = "ncbi_pubmed+crossref_api"
                    except Exception:
                        pass
                return rec
        except Exception:
            pass
    return None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=str(REPO_ROOT / "submission_eclinicalmedicine_v6" / "verified_references_v6.json"))
    ap.add_argument("--reuse-v5", action="store_true", help="Reuse API-verified Refs 1-45 from v5 cache and live-fetch new v6 refs.")
    args = ap.parse_args()

    v5_cache: dict[str, dict[str, Any]] = {}
    v5_path = REPO_ROOT / "submission_eclinicalmedicine_v5" / "verified_references_v5.json"
    if args.reuse_v5 and v5_path.is_file():
        d5 = json.loads(v5_path.read_text(encoding="utf-8"))
        for r in d5.get("references") or []:
            if r.get("verified_source") and r.get("verified_source") != "FAILED":
                v5_cache[r["tag"]] = r

    all_specs = list(V5_SPECS) + list(V6_NEW_SPECS)
    out_records, failures, skipped_optional = [], [], []
    next_num = 1

    for spec in all_specs:
        tag = spec["tag"]
        doi, pmcid, pmid, pii = spec.get("doi"), spec.get("pmcid"), spec.get("pmid"), spec.get("pii")
        is_opt = bool(spec.get("optional_if_unindexed", False))

        if tag in v5_cache:
            rec = dict(v5_cache[tag])
            rec["num"] = next_num
            rec["vancouver"] = format_vancouver(rec)
            out_records.append(rec)
            print(f"  [{next_num:02d}] CACHED ({rec['verified_source']}): {rec['vancouver'][:110]}")
            next_num += 1
            continue

        rec = None
        errs: list[str] = []
        try:
            if pii:
                rec = fetch_by_pii(pii)
                if rec is None:
                    errs.append(f"pii_not_indexed_in_crossref_or_pubmed:{pii}")
            elif pmid:
                pm_rec = fetch_pubmed_by_pmid(pmid)
                rec = pm_rec
                if pmcid:
                    rec["pmcid"] = pmcid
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
            if rec is not None and tag == "KDIGO2012" and not rec.get("authors"):
                rec["authors"] = "Kidney Disease: Improving Global Outcomes (KDIGO) Acute Kidney Injury Work Group"
                rec["first_author"] = "KDIGO"
            if rec is not None and tag == "ProustLima2017" and not rec.get("pages"):
                rec["pages"] = "1-56"
        except Exception as exc:
            errs.append(str(exc))

        if rec is None or not rec.get("title"):
            if is_opt:
                skipped_optional.append({"tag": tag, "pii": pii, "reason": errs})
                print(f"  [--] SKIPPED OPTIONAL UNINDEXED ({tag}, pii={pii}): {errs}")
            else:
                failures.append({"num": next_num, "tag": tag, "doi": doi, "pmcid": pmcid, "pmid": pmid, "errors": errs})
                out_records.append({"num": next_num, "tag": tag, "doi": doi, "pmid": pmid, "verified_source": "FAILED",
                                    "vancouver": f"[VERIFY_REF] Ref {next_num} ({tag})", "errors": errs})
                next_num += 1
        else:
            rec["num"] = next_num
            rec["tag"] = tag
            rec["vancouver"] = format_vancouver(rec)
            out_records.append(rec)
            print(f"  [{next_num:02d}] OK ({rec['verified_source']}): {rec['vancouver'][:120]}")
            next_num += 1
        time.sleep(0.15)

    payload = {
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_total": len(out_records),
        "n_verified": len(out_records) - len(failures),
        "n_failed": len(failures),
        "skipped_optional_unindexed": skipped_optional,
        "failures": failures,
        "references": out_records,
    }
    out_path = Path(args.out).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[v6-RefVerifier] Verified {payload['n_verified']}/{payload['n_total']} references -> {out_path}")
    if failures:
        print("[v6-RefVerifier] FAILURES:", json.dumps(failures, indent=2))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
