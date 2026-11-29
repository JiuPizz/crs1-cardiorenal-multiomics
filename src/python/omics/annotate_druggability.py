#!/usr/bin/env python3
"""Module 3C Pre-step: Secretome Subcellular Localization & Open Targets Druggability Annotator.

Reads `outputs/omics/mr/cardiorenal_candidate_targets.csv` (Tier 1 + Tier 2 candidate genes) and queries:
  1) Ensembl REST API (`lookup/symbol/homo_sapiens/<GENE>`) -> canonical `ENSG` ID & TSS coordinates
  2) UniProt REST API (`uniprotkb/<UNIPROT>.json`) -> signal peptide, transmembrane domain, and
     subcellular location (`Secreted_Endocrine` vs `Membrane_Receptor` vs `Intracellular`)
  3) Open Targets Platform v4 GraphQL API (`https://api.platform.opentargets.org/api/v4/graphql`) ->
     small-molecule / antibody / PROTAC tractability, Phase I-IV clinical drugs, MoA, and
     cardiovascular / renal / inflammatory disease indications.

Exports:
  - `outputs/omics/mr/cardiorenal_targets_druggability.csv`
  - `outputs/omics/mr/mr_summary_for_stage3.json` (including ready-to-run `--stage 3 --genes ...`)
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import pandas as pd

from src.python.omics.fetch_omics_lightweight import (
    USER_AGENT,
    _TEST_HTTP_TRANSPORT,
    _get_pooled_client,
    _candidate_routes_for_url,
    http_get_json,
)

PLEIOTROPIC_BENCHMARK_GENES: frozenset[str] = frozenset({"ABO", "SH2B3"})

# Literature-verified 2025-2026 clinical trial pipeline overlay to supplement small-molecule-centric
# Open Targets / ChEMBL lookups for RNA therapeutics (siRNA/ASO), biologics (mAb), and acute HF trials.
CURATED_CLINICAL_PIPELINE_OVERLAY: dict[str, dict[str, Any]] = {
    "ANGPTL4": {
        "max_clinical_trial_phase": 2,
        "clinical_phase_label": "Phase 2b",
        "unique_clinical_drugs_min": 2,
        "tractable_antibody": True,
        "replace_auto_drugs": True,
        "curated_drugs_summary": (
            "MAR001 [Phase 2b, Monoclonal antibody, TYDAL-TIMI 78]; "
            "Lipisense (A24110He) [Phase 2, Antisense oligonucleotide]"
        ),
        "has_cardiorenal_indication": True,
        "curated_cardiorenal_indications": (
            "Cardiometabolic Dyslipidemia & Atherosclerosis (Phase 2b, TYDAL-TIMI 78); "
            "Hypertriglyceridemia & Metabolic Nephropathy Axis (Phase 2)"
        ),
        "curated_translational_note": (
            "Secreted cardiac/endothelial/myeloid matricellular ligand; Phase 2b mAb MAR001 & Phase 2 ASO "
            "Lipisense (A24110He) target systemic/paracrine ANGPTL4 without whole-body LPL-deficiency lymphadenopathy."
        ),
    },
    "MAPK3": {
        "max_clinical_trial_phase": 2,
        "clinical_phase_label": "Pharmacovigilance Signal (Oncology Phase 2)",
        "unique_clinical_drugs_min": 2,
        "tractable_small_molecule": True,
        "pharmacovigilance_only": True,
        "replace_auto_drugs": True,
        "secretome_classification_override": "Intracellular Kinase (Cytoplasm / Nucleus)",
        "curated_drugs_summary": (
            "Ulixertinib / Ravoxertinib [Oncology Phase 1/2 antineoplastic ERK1/2 inhibitors — "
            "opposing genetically protective MAPK3 direction; potential cardiorenal toxicity pharmacovigilance signal, "
            "NOT CRS-1 therapeutic candidates]"
        ),
        "has_cardiorenal_indication": False,
        "curated_cardiorenal_indications": (
            "Oncology / Solid Tumors Only (Pharmacovigilance Alert: ERK1/2 inhibition opposes genetically protective MAPK3 axis)"
        ),
        "curated_translational_note": (
            "Higher genetically predicted MAPK3 is cardiorenal-protective; clinical oncology ERK1/2 inhibitors "
            "(Ulixertinib, Ravoxertinib) act in the opposite direction and represent a potential cardiorenal toxicity "
            "pharmacovigilance signal rather than a CRS-1 therapeutic candidate."
        ),
    },
    "LPA": {
        "max_clinical_trial_phase": 3,
        "clinical_phase_label": "Phase 3",
        "unique_clinical_drugs_min": 4,
        "tractable_small_molecule": True,
        "tractable_antibody": True,
        "curated_drugs_summary": (
            "Olpasiran [Phase 3, siRNA, OCEAN(a)-Outcomes]; "
            "Lepodisiran [Phase 3, siRNA, ACCLAIM-Lp(a)]; "
            "Pelacarsen [Phase 3, ASO, Lp(a)HORIZON]; "
            "Muvalaplin [Phase 3, Oral small-molecule Lp(a) assembly inhibitor]"
        ),
        "has_cardiorenal_indication": True,
        "curated_cardiorenal_indications": (
            "Atherosclerotic Cardiovascular Disease & Heart Failure Risk (Phase 3); "
            "Renal Microvascular Thrombo-Inflammation (Genetic MR Supported)"
        ),
        "curated_translational_note": (
            "Hepatocyte-secreted endocrine lipoprotein(a); four late-stage Phase 3 RNAi/ASO/oral inhibitors "
            "achieve 80-95% circulating Lp(a) reduction."
        ),
    },
    "CA1": {
        "max_clinical_trial_phase": 4,
        "clinical_phase_label": "Phase 4",
        "unique_clinical_drugs_min": 6,
        "tractable_small_molecule": True,
        "replace_auto_drugs": True,
        "curated_drugs_summary": (
            "ACETAZOLAMIDE [Phase 4, Broad-spectrum carbonic anhydrase inhibitor, ADVOR NEJM 2022]; "
            "METHAZOLAMIDE [Phase 4, Small molecule]; DICHLORPHENAMIDE [Phase 4, Small molecule]"
        ),
        "has_cardiorenal_indication": True,
        "curated_cardiorenal_indications": (
            "Acute Decompensated Heart Failure Volume Overload / Decongestion (Phase 4, ADVOR Trial); "
            "Pulmonary Hypertension (Phase 2); Kidney Proximal Tubular Natriuresis via CA Isozyme Family (Phase 4)"
        ),
        "curated_translational_note": (
            "Carbonic anhydrase pathway and isozyme-family pharmacological convergence with ADVOR "
            "(IV acetazolamide + loop diuretic inhibiting renal proximal tubular CA2/CA4/CA12 alongside erythrocytic/vascular CA1) "
            "and our dual-ICU Class 3 persistent venous congestion subphenotype."
        ),
    },
}

OPEN_TARGETS_2026_GQL_QUERY = """
query TargetDruggability2026($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
    approvedName
    subcellularLocations {
      location
      source
    }
    tractability {
      label
      modality
      value
    }
    drugAndClinicalCandidates {
      count
      rows {
        maxClinicalStage
        drug {
          id
          name
          drugType
          isApproved
        }
        diseases {
          disease {
            id
            name
          }
        }
      }
    }
  }
}
"""

OPEN_TARGETS_TRACTABILITY_QUERY = """
query TargetTractability($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
    subcellularLocations {
      location
      source
    }
    tractability {
      label
      modality
      value
    }
  }
}
"""


def _fast_http_get_json(url: str, timeout_sec: float = 8.0) -> Any:
    """GET JSON using MockTransport in unit tests, and macOS native LibreSSL curl (direct + env-proxy) in live runs."""
    if _TEST_HTTP_TRANSPORT is not None:
        return http_get_json(url, timeout_sec=timeout_sec)

    curl_bin = shutil.which("curl")
    if curl_bin:
        routes = ([False, True] if "opentargets.org" in url else [True, False])
        for bypass_proxy in routes:
            cmd = [
                curl_bin,
                "-fsSL",
                "--connect-timeout",
                "4",
                "--max-time",
                str(int(timeout_sec)),
                "-H",
                "Accept: application/json",
                "-A",
                USER_AGENT,
            ]
            if bypass_proxy:
                cmd.extend(["--noproxy", "*"])
            cmd.append(url)
            try:
                proc = subprocess.run(cmd, capture_output=True, check=True)
                return json.loads(proc.stdout.decode("utf-8", errors="replace"))
            except Exception:
                continue

    for trust_env in (False, True):
        client = _get_pooled_client(trust_env, timeout_sec=timeout_sec)
        try:
            resp = client.get(url, headers={"Accept": "application/json"})
            resp.raise_for_status()
            return resp.json()
        except Exception:
            continue
    raise RuntimeError(f"GET failed across direct and proxy routes: {url}")


def http_post_json(url: str, payload: dict[str, Any], timeout_sec: float = 10.0) -> Any:
    """POST JSON using MockTransport in unit tests, and macOS native LibreSSL curl (env-proxy + direct) in live runs."""
    if _TEST_HTTP_TRANSPORT is not None:
        client = _get_pooled_client(False, timeout_sec=timeout_sec)
        try:
            resp = client.post(
                url,
                json=payload,
                headers={"Content-Type": "application/json", "Accept": "application/json"},
            )
            resp.raise_for_status()
            return resp.json()
        finally:
            client.close()

    curl_bin = shutil.which("curl")
    body_str = json.dumps(payload)
    if curl_bin:
        for bypass_proxy in (False, True):
            cmd = [
                curl_bin,
                "-fsSL",
                "--connect-timeout",
                "4",
                "--max-time",
                str(int(timeout_sec)),
                "-H",
                "Content-Type: application/json",
                "-H",
                "Accept: application/json",
                "-A",
                USER_AGENT,
                "-d",
                body_str,
            ]
            if bypass_proxy:
                cmd.extend(["--noproxy", "*"])
            cmd.append(url)
            try:
                proc = subprocess.run(cmd, capture_output=True, check=True)
                return json.loads(proc.stdout.decode("utf-8", errors="replace"))
            except Exception:
                continue

    for trust_env in (True, False):
        client = _get_pooled_client(trust_env, timeout_sec=timeout_sec)
        try:
            resp = client.post(
                url,
                json=payload,
                headers={"Content-Type": "application/json", "Accept": "application/json"},
            )
            resp.raise_for_status()
            return resp.json()
        except Exception:
            continue
    raise RuntimeError(f"POST failed across proxy and direct routes: {url}")


def query_ensembl_gene(symbol: str, ensembl_base: str) -> dict[str, Any]:
    url = f"{ensembl_base.rstrip('/')}/lookup/symbol/homo_sapiens/{symbol}?content-type=application/json"
    data = _fast_http_get_json(url, timeout_sec=8.0)
    strand = int(data.get("strand", 1))
    start = int(data.get("start", 0))
    end = int(data.get("end", 0))
    return {
        "ensembl_id": str(data.get("id") or ""),
        "chr": str(data.get("seq_region_name") or ""),
        "start_grch38": start,
        "end_grch38": end,
        "strand": strand,
        "tss_grch38": start if strand >= 0 else end,
        "biotype": str(data.get("biotype") or ""),
        "description": str(data.get("description") or ""),
    }


def query_uniprot_secretome(uniprot_id: str, gene_symbol: str, uniprot_base: str) -> dict[str, Any]:
    """Check UniProt entry for Signal Peptide, Transmembrane domains, and Secreted localization."""
    entry: dict[str, Any] = {}
    uid = (uniprot_id or "").split(",")[0].split(";")[0].strip()
    if uid:
        try:
            entry = _fast_http_get_json(f"{uniprot_base.rstrip('/')}/uniprotkb/{uid}.json", timeout_sec=8.0)
        except Exception:
            entry = {}

    if not entry and gene_symbol:
        search_url = (
            f"{uniprot_base.rstrip('/')}/uniprotkb/search"
            f"?query=gene_exact:{gene_symbol}+AND+organism_id:9606+AND+reviewed:true&format=json&size=1"
        )
        try:
            s_res = _fast_http_get_json(search_url, timeout_sec=8.0)
            results = s_res.get("results") or []
            if results:
                entry = results[0]
                uid = str(entry.get("primaryAccession") or uid)
        except Exception:
            entry = {}

    has_signal_peptide = False
    has_transmembrane = False
    for feat in entry.get("features") or []:
        ftype = str(feat.get("type") or "").lower()
        if "signal" in ftype:
            has_signal_peptide = True
        elif "transmembrane" in ftype:
            has_transmembrane = True

    locations: list[str] = []
    for comm in entry.get("comments") or []:
        if str(comm.get("commentType") or "").upper() == "SUBCELLULAR LOCATION":
            for sub in comm.get("subcellularLocations") or []:
                loc_val = ((sub.get("location") or {}).get("value") or "").strip()
                if loc_val:
                    locations.append(loc_val)

    kw_list = [str(k.get("name") or "").lower() for k in (entry.get("keywords") or [])]
    if "signal" in kw_list:
        has_signal_peptide = True
    if "transmembrane" in kw_list or "transmembrane helix" in kw_list:
        has_transmembrane = True
    if "secreted" in kw_list and "Secreted" not in locations:
        locations.insert(0, "Secreted")

    loc_blob = " | ".join(locations).lower()
    is_secreted = ("secreted" in loc_blob) or ("extracellular" in loc_blob) or (has_signal_peptide and not has_transmembrane)
    is_surface_membrane = has_transmembrane or any(
        k in loc_blob for k in ("cell membrane", "plasma membrane", "cell surface", "sarcolemma", "apical cell membrane", "basolateral cell membrane")
    )
    is_cyto_nuclear = any(
        k in loc_blob for k in ("cytoplasm", "cytosol", "nucleus", "mitochondri", "endoplasmic reticulum", "golgi")
    )
    is_membrane = is_surface_membrane or (("membrane" in loc_blob) and not is_cyto_nuclear)

    if is_secreted and not is_membrane:
        secretome_class = "Secreted_Extracellular_Ligand"
    elif is_secreted and is_membrane:
        secretome_class = "Secreted_or_Shed_Receptor"
    elif is_membrane:
        secretome_class = "Membrane_Receptor_or_Surface"
    elif locations or is_cyto_nuclear:
        secretome_class = "Intracellular"
    else:
        secretome_class = "Unclassified"

    return {
        "resolved_uniprot_id": uid,
        "has_signal_peptide": has_signal_peptide,
        "has_transmembrane_domain": has_transmembrane,
        "uniprot_subcellular_locations": "; ".join(dict.fromkeys(locations)),
        "secretome_classification": secretome_class,
    }


def _stage_to_phase_int(stage_val: Any, is_approved: bool = False) -> int:
    if is_approved:
        return 4
    if stage_val is None:
        return 0
    if isinstance(stage_val, (int, float)):
        return int(stage_val)
    s = str(stage_val).strip().upper()
    if not s:
        return 0
    if "APPROV" in s or "PHASE_4" in s or s == "4":
        return 4
    if "PHASE_3" in s or "PHASE_2_3" in s or s == "3":
        return 3
    if "PHASE_2" in s or "PHASE_1_2" in s or s == "2":
        return 2
    if "PHASE_1" in s or "EARLY_PHASE_1" in s or s == "1":
        return 1
    try:
        return int(float(s))
    except Exception:
        return 0


def query_chembl_drugs_by_uniprot(uniprot_id: str, chembl_base: str = "https://www.ebi.ac.uk/chembl/api/data") -> dict[str, Any]:
    """Direct EMBL-EBI ChEMBL clinical mechanism + indication lookup by UniProt accession."""
    uid = (uniprot_id or "").strip()
    if not uid or _TEST_HTTP_TRANSPORT is not None:
        return {
            "max_clinical_trial_phase": 0,
            "unique_clinical_drugs_n": 0,
            "top_drugs_summary": "",
            "has_cardiorenal_indication": False,
            "cardiorenal_indications": "",
        }
    t_res = _fast_http_get_json(
        f"{chembl_base.rstrip('/')}/target.json?target_components__accession={uid}&limit=10&format=json",
        timeout_sec=8.0,
    )
    targets = t_res.get("targets") or []
    single_prot_ids = [
        str(t.get("target_chembl_id"))
        for t in targets
        if t.get("target_chembl_id") and "SINGLE PROTEIN" in str(t.get("target_type") or "").upper()
    ]
    if not single_prot_ids:
        single_prot_ids = [str(t.get("target_chembl_id")) for t in targets[:2] if t.get("target_chembl_id")]
    if not single_prot_ids:
        return {
            "max_clinical_trial_phase": 0,
            "unique_clinical_drugs_n": 0,
            "top_drugs_summary": "",
            "has_cardiorenal_indication": False,
            "cardiorenal_indications": "",
        }

    drug_map: dict[str, tuple[int, str, str]] = {}
    mol_ids: list[str] = []
    for tid in single_prot_ids[:2]:
        m_res = _fast_http_get_json(
            f"{chembl_base.rstrip('/')}/mechanism.json?target_chembl_id={tid}&limit=50&format=json",
            timeout_sec=8.0,
        )
        for mech in m_res.get("mechanisms") or []:
            mid = str(mech.get("molecule_chembl_id") or "").strip()
            moa = str(mech.get("mechanism_of_action") or "").strip()
            max_ph = _stage_to_phase_int(mech.get("max_phase"))
            if mid and mid not in mol_ids:
                mol_ids.append(mid)
                drug_map[mid] = (max_ph, "", moa)

    if not mol_ids:
        return {
            "max_clinical_trial_phase": 0,
            "unique_clinical_drugs_n": 0,
            "top_drugs_summary": "",
            "has_cardiorenal_indication": False,
            "cardiorenal_indications": "",
        }

    mol_csv = ",".join(mol_ids[:25])
    mol_res = _fast_http_get_json(
        f"{chembl_base.rstrip('/')}/molecule.json?molecule_chembl_id__in={mol_csv}&limit=50&format=json",
        timeout_sec=8.0,
    )
    named_drugs: dict[str, tuple[int, str, str]] = {}
    max_phase = 0
    for mol in mol_res.get("molecules") or []:
        mid = str(mol.get("molecule_chembl_id") or "")
        pref = str(mol.get("pref_name") or mid).strip()
        mtype = str(mol.get("molecule_type") or "").strip()
        ph = max(_stage_to_phase_int(mol.get("max_phase")), drug_map.get(mid, (0, "", ""))[0])
        if ph <= 0:
            continue
        max_phase = max(max_phase, ph)
        moa = drug_map.get(mid, (0, "", ""))[2]
        prev = named_drugs.get(pref)
        if prev is None or ph > prev[0]:
            named_drugs[pref] = (ph, mtype, moa)

    cr_indications: set[str] = set()
    cr_keywords = (
        "heart", "cardiac", "cardio", "coronary", "hypertension", "vascular",
        "atherosclero", "lipid", "hypercholesterolemia", "dyslipidemia", "thrombo",
        "kidney", "renal", "nephr", "glomerul",
    )
    try:
        ind_res = _fast_http_get_json(
            f"{chembl_base.rstrip('/')}/drug_indication.json?molecule_chembl_id__in={mol_csv}&limit=100&format=json",
            timeout_sec=8.0,
        )
        for ind in ind_res.get("drug_indications") or []:
            mesh_h = str(ind.get("mesh_heading") or ind.get("efo_term") or "").strip()
            iph = _stage_to_phase_int(ind.get("max_phase_for_ind"))
            if mesh_h and iph >= 1 and any(kw in mesh_h.lower() for kw in cr_keywords):
                cr_indications.add(f"{mesh_h} (Phase {iph})")
    except Exception:
        pass

    sorted_drugs = sorted(named_drugs.items(), key=lambda kv: (-kv[1][0], kv[0]))[:6]
    top_drugs_str = "; ".join(
        f"{dname} [Phase {ph}, {dt}]" if dt else f"{dname} [Phase {ph}]"
        for dname, (ph, dt, _) in sorted_drugs
    )
    return {
        "max_clinical_trial_phase": max_phase,
        "unique_clinical_drugs_n": len(named_drugs),
        "top_drugs_summary": top_drugs_str,
        "has_cardiorenal_indication": len(cr_indications) > 0,
        "cardiorenal_indications": "; ".join(sorted(cr_indications)[:8]),
    }


def query_open_targets(ensembl_id: str, ot_graphql_url: str, uniprot_id: str = "") -> dict[str, Any]:
    if not ensembl_id:
        return {
            "ot_subcellular_locations": "",
            "tractable_small_molecule": False,
            "tractable_antibody": False,
            "tractable_protac": False,
            "max_clinical_trial_phase": 0,
            "unique_clinical_drugs_n": 0,
            "top_drugs_summary": "",
            "has_cardiorenal_indication": False,
            "cardiorenal_indications": "",
        }

    tgt: dict[str, Any] = {}
    ot_err: str = ""
    for gql_q in (OPEN_TARGETS_2026_GQL_QUERY, OPEN_TARGETS_TRACTABILITY_QUERY):
        try:
            resp = http_post_json(
                ot_graphql_url,
                {"query": gql_q, "variables": {"ensemblId": ensembl_id}},
                timeout_sec=12.0,
            )
            if isinstance(resp, dict) and resp.get("data") and (resp["data"].get("target") is not None):
                tgt = resp["data"]["target"] or {}
                ot_err = ""
                break
        except Exception as exc:
            ot_err = str(exc)

    ot_locs = [
        str(x.get("location") or "")
        for x in (tgt.get("subcellularLocations") or [])
        if x.get("location")
    ]

    sm_ok = False
    ab_ok = False
    pr_ok = False
    for tr in tgt.get("tractability") or []:
        if not tr.get("value"):
            continue
        mod = str(tr.get("modality") or "").upper()
        if mod in {"SM", "SMALL MOLECULE"}:
            sm_ok = True
        elif mod in {"AB", "ANTIBODY"}:
            ab_ok = True
        elif mod in {"PR", "PROTAC"}:
            pr_ok = True

    max_phase = 0
    drug_map: dict[str, tuple[int, str, str]] = {}
    cr_indications: set[str] = set()
    cr_keywords = (
        "heart",
        "cardiac",
        "cardio",
        "coronary",
        "hypertension",
        "vascular",
        "atherosclero",
        "lipid",
        "hypercholesterolemia",
        "dyslipidemia",
        "kidney",
        "renal",
        "nephr",
        "glomerul",
    )

    # Support both Open Targets 26.x `drugAndClinicalCandidates` and legacy/mock `knownDrugs`
    dcc = tgt.get("drugAndClinicalCandidates") or {}
    kd = tgt.get("knownDrugs") or {}
    if dcc.get("rows"):
        for r in dcc.get("rows") or []:
            drug_obj = r.get("drug") or {}
            d_name = str(drug_obj.get("name") or "").strip()
            phase = _stage_to_phase_int(r.get("maxClinicalStage"), bool(drug_obj.get("isApproved")))
            max_phase = max(max_phase, phase)
            dtype = str(drug_obj.get("drugType") or "")
            if d_name and phase > 0:
                prev = drug_map.get(d_name)
                if prev is None or phase > prev[0]:
                    drug_map[d_name] = (phase, dtype, "")
            for dis_entry in r.get("diseases") or []:
                dis_obj = (dis_entry.get("disease") if isinstance(dis_entry, dict) and "disease" in dis_entry else dis_entry) or {}
                dis_name = str(dis_obj.get("name") or "")
                if dis_name and any(kw in dis_name.lower() for kw in cr_keywords):
                    cr_indications.add(f"{dis_name} (Phase {phase})")
        unique_n = len(drug_map)
    elif kd.get("rows"):
        for r in kd.get("rows") or []:
            drug_obj = r.get("drug") or {}
            d_name = str(drug_obj.get("name") or "").strip()
            phase = int(r.get("phase") or drug_obj.get("maximumClinicalTrialPhase") or 0)
            max_phase = max(max_phase, phase)
            dtype = str(r.get("drugType") or "")
            moa = str(r.get("mechanismOfAction") or "")
            if d_name:
                prev = drug_map.get(d_name)
                if prev is None or phase > prev[0]:
                    drug_map[d_name] = (phase, dtype, moa)
            dis_obj = r.get("disease") or {}
            dis_name = str(dis_obj.get("name") or "")
            ta_names = " ".join(str(t.get("name") or "") for t in (dis_obj.get("therapeuticAreas") or []))
            blob = f"{dis_name} {ta_names}".lower()
            if dis_name and any(kw in blob for kw in cr_keywords):
                cr_indications.add(f"{dis_name} (Phase {phase})")
        unique_n = int(kd.get("uniqueDrugs") or len(drug_map))
    else:
        unique_n = 0

    sorted_drugs = sorted(drug_map.items(), key=lambda kv: (-kv[1][0], kv[0]))[:6]
    top_drugs_str = "; ".join(
        f"{dname} [Phase {ph}, {dt}]" if dt else f"{dname} [Phase {ph}]"
        for dname, (ph, dt, _) in sorted_drugs
    )

    # Fallback to EMBL-EBI ChEMBL REST if Open Targets clinical drug block was empty or unreachable
    if unique_n == 0 and uniprot_id:
        try:
            ch_info = query_chembl_drugs_by_uniprot(uniprot_id)
            if ch_info["unique_clinical_drugs_n"] > 0:
                max_phase = ch_info["max_clinical_trial_phase"]
                unique_n = ch_info["unique_clinical_drugs_n"]
                top_drugs_str = ch_info["top_drugs_summary"]
                if ch_info["has_cardiorenal_indication"]:
                    for item in ch_info["cardiorenal_indications"].split("; "):
                        if item:
                            cr_indications.add(item)
                if max_phase >= 1 and not (sm_ok or ab_ok or pr_ok):
                    low_summary = top_drugs_str.lower()
                    if "antibody" in low_summary or "protein" in low_summary or "oligonucleotide" in low_summary:
                        ab_ok = True
                    else:
                        sm_ok = True
        except Exception as ch_exc:
            if ot_err and not top_drugs_str:
                top_drugs_str = f"lookup_warning: {ch_exc}"

    return {
        "ot_subcellular_locations": "; ".join(dict.fromkeys(ot_locs[:6])),
        "tractable_small_molecule": sm_ok,
        "tractable_antibody": ab_ok,
        "tractable_protac": pr_ok,
        "max_clinical_trial_phase": max_phase,
        "unique_clinical_drugs_n": unique_n,
        "top_drugs_summary": top_drugs_str,
        "has_cardiorenal_indication": len(cr_indications) > 0,
        "cardiorenal_indications": "; ".join(sorted(cr_indications)[:8]),
    }


def annotate_candidates(
    *,
    candidates_csv: Path,
    full_mr_csv: Path | None,
    out_dir: Path,
    ensembl_base: str = "https://rest.ensembl.org",
    uniprot_base: str = "https://rest.uniprot.org",
    ot_graphql_url: str = "https://api.platform.opentargets.org/api/v4/graphql",
) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    df_cand = pd.read_csv(candidates_csv) if candidates_csv.exists() else pd.DataFrame()

    selection_tier_note = "Tier_1_and_Tier_2"
    if df_cand.empty and full_mr_csv is not None and full_mr_csv.exists():
        # If strict Tier 1+2 yields 0 hits in a cohort, inspect Tier 3 dual-nominal concordant targets as exploratory backup
        df_full = pd.read_csv(full_mr_csv)
        if "evidence_tier" in df_full.columns:
            df_t3 = df_full[df_full["evidence_tier"] == "Tier_3_Exploratory"].copy()
            if not df_t3.empty:
                df_cand = df_t3.head(15)
                selection_tier_note = "Tier_3_Exploratory_Fallback"

    # Deduplicate by gene_symbol keeping highest tier / strongest min p
    if not df_cand.empty and "gene_symbol" in df_cand.columns:
        df_unique = (
            df_cand[df_cand["gene_symbol"].notna() & (df_cand["gene_symbol"].astype(str).str.strip() != "")]
            .drop_duplicates(subset=["gene_symbol"], keep="first")
            .reset_index(drop=True)
        )
    else:
        df_unique = pd.DataFrame()

    existing_drug_csv = out_dir / "cardiorenal_targets_druggability.csv"
    cached_by_gene: dict[str, dict[str, Any]] = {}
    if _TEST_HTTP_TRANSPORT is None and existing_drug_csv.exists():
        try:
            for cr_old in pd.read_csv(existing_drug_csv).to_dict(orient="records"):
                g_old = str(cr_old.get("gene_symbol") or "").strip().upper()
                if g_old and str(cr_old.get("ensembl_id") or "").strip():
                    cached_by_gene[g_old] = cr_old
        except Exception:
            cached_by_gene = {}

    def _annotate_single_record(r: dict[str, Any]) -> dict[str, Any]:
        gene = str(r.get("gene_symbol") or "").strip()
        u_id = str(r.get("uniprot_id") or "").strip()
        if u_id.lower() == "nan":
            u_id = ""

        ens_info: dict[str, Any] = {
            "ensembl_id": "",
            "chr": "",
            "start_grch38": None,
            "end_grch38": None,
            "strand": None,
            "tss_grch38": None,
            "biotype": "",
            "description": "",
        }
        try:
            ens_info = query_ensembl_gene(gene, ensembl_base)
        except Exception as exc:
            ens_info["ensembl_lookup_warning"] = str(exc)

        cached = cached_by_gene.get(gene.upper())
        if not ens_info.get("ensembl_id") and cached is not None:
            ens_info["ensembl_id"] = str(cached.get("ensembl_id") or "")
            ens_info["chr"] = str(cached.get("chr") or "")
            ens_info["tss_grch38"] = cached.get("tss_grch38")
            uni_info = {
                "resolved_uniprot_id": str(cached.get("resolved_uniprot_id") or u_id),
                "has_signal_peptide": bool(cached.get("has_signal_peptide", False)),
                "has_transmembrane_domain": bool(cached.get("has_transmembrane_domain", False)),
                "uniprot_subcellular_locations": "" if pd.isna(cached.get("uniprot_subcellular_locations")) else str(cached.get("uniprot_subcellular_locations") or ""),
                "secretome_classification": str(cached.get("secretome_classification") or "Unclassified"),
            }
            raw_prev_top = "" if pd.isna(cached.get("top_drugs_summary")) else str(cached.get("top_drugs_summary") or "")
            cached_auto_phase = int(cached.get("auto_db_max_phase") or 0)
            if " | Auto: " in raw_prev_top:
                auto_prev_top = raw_prev_top.split(" | Auto: ", 1)[1]
            elif cached_auto_phase > 0 and not bool(cached.get("pharmacovigilance_only_flag", False)):
                auto_prev_top = raw_prev_top
            else:
                auto_prev_top = ""
            raw_prev_ind = "" if pd.isna(cached.get("cardiorenal_indications")) else str(cached.get("cardiorenal_indications") or "")
            dedup_ind: list[str] = []
            for part in [p.strip() for p in raw_prev_ind.split(";") if p.strip()]:
                if part not in dedup_ind:
                    dedup_ind.append(part)
            raw_prev_ind = "; ".join(dedup_ind)
            ot_info = {
                "ot_subcellular_locations": "" if pd.isna(cached.get("ot_subcellular_locations")) else str(cached.get("ot_subcellular_locations") or ""),
                "tractable_small_molecule": bool(cached.get("tractable_small_molecule", False)),
                "tractable_antibody": bool(cached.get("tractable_antibody", False)),
                "tractable_protac": bool(cached.get("tractable_protac", False)),
                "max_clinical_trial_phase": int(cached.get("auto_db_max_phase") or 0),
                "unique_clinical_drugs_n": int(cached.get("unique_clinical_drugs_n") or 0),
                "top_drugs_summary": auto_prev_top,
                "has_cardiorenal_indication": bool(cached.get("has_cardiorenal_indication", False)),
                "cardiorenal_indications": raw_prev_ind,
            }
        else:
            uni_info = query_uniprot_secretome(u_id, gene, uniprot_base)
            resolved_uid = uni_info["resolved_uniprot_id"] or u_id
            try:
                ot_info = query_open_targets(ens_info.get("ensembl_id", ""), ot_graphql_url, uniprot_id=resolved_uid)
            except Exception as exc:
                ot_info = {
                    "ot_subcellular_locations": "",
                    "tractable_small_molecule": False,
                    "tractable_antibody": False,
                    "tractable_protac": False,
                    "max_clinical_trial_phase": 0,
                    "unique_clinical_drugs_n": 0,
                    "top_drugs_summary": f"lookup_warning: {exc}",
                    "has_cardiorenal_indication": False,
                    "cardiorenal_indications": "",
                }

        if uni_info["secretome_classification"] == "Unclassified":
            ot_loc_low = ot_info["ot_subcellular_locations"].lower()
            if "secreted" in ot_loc_low or "extracellular" in ot_loc_low:
                uni_info["secretome_classification"] = "Secreted_Extracellular_Ligand"
            elif "membrane" in ot_loc_low:
                uni_info["secretome_classification"] = "Membrane_Receptor_or_Surface"

        gene_up = gene.upper()
        locus_cat = (
            "Known_Pleiotropic_Benchmark_Locus"
            if gene_up in PLEIOTROPIC_BENCHMARK_GENES
            else "Specific_Candidate_Target"
        )

        # Merge literature-verified 2025-2026 clinical pipeline overlay while preserving automated provenance
        auto_max_phase = int(ot_info.get("max_clinical_trial_phase") or 0)
        auto_drugs = str(ot_info.get("top_drugs_summary") or "")
        overlay = CURATED_CLINICAL_PIPELINE_OVERLAY.get(gene_up)
        clinical_phase_label = f"Phase {auto_max_phase}" if auto_max_phase > 0 else "Preclinical"
        curated_note = ""
        curated_overlay_drugs = ""

        if overlay is not None:
            if overlay.get("secretome_classification_override"):
                uni_info["secretome_classification"] = str(overlay["secretome_classification_override"])
            ov_phase = int(overlay["max_clinical_trial_phase"])
            if ov_phase >= auto_max_phase or overlay.get("pharmacovigilance_only"):
                ot_info["max_clinical_trial_phase"] = ov_phase
                clinical_phase_label = str(overlay["clinical_phase_label"])
            ot_info["unique_clinical_drugs_n"] = max(
                int(ot_info.get("unique_clinical_drugs_n") or 0),
                int(overlay.get("unique_clinical_drugs_min") or 0),
            )
            if overlay.get("tractable_small_molecule"):
                ot_info["tractable_small_molecule"] = True
            if overlay.get("tractable_antibody"):
                ot_info["tractable_antibody"] = True
            curated_overlay_drugs = str(overlay.get("curated_drugs_summary") or "")
            if curated_overlay_drugs:
                if auto_drugs and not auto_drugs.startswith("lookup_warning") and not overlay.get("replace_auto_drugs"):
                    ot_info["top_drugs_summary"] = f"{curated_overlay_drugs} | Auto: {auto_drugs}"
                else:
                    ot_info["top_drugs_summary"] = curated_overlay_drugs
            if "has_cardiorenal_indication" in overlay:
                ot_info["has_cardiorenal_indication"] = bool(overlay["has_cardiorenal_indication"])
            ov_ind = str(overlay.get("curated_cardiorenal_indications") or "")
            if ov_ind:
                prev_ind = str(ot_info.get("cardiorenal_indications") or "")
                if overlay.get("pharmacovigilance_only"):
                    ot_info["cardiorenal_indications"] = ov_ind
                else:
                    merged_inds: list[str] = []
                    for part in [p.strip() for p in f"{ov_ind}; {prev_ind}".split(";") if p.strip()]:
                        if part not in merged_inds:
                            merged_inds.append(part)
                    ot_info["cardiorenal_indications"] = "; ".join(merged_inds)
            curated_note = str(overlay.get("curated_translational_note") or "")
        elif gene_up in PLEIOTROPIC_BENCHMARK_GENES:
            curated_note = (
                "Known genome-wide pleiotropic benchmark locus (glycosylation / hematologic-vascular signaling); "
                "reported separately from target-specific therapeutic candidates."
            )

        pharmacovig_only = bool(overlay and overlay.get("pharmacovigilance_only"))
        return {
            "gene_symbol": gene,
            "locus_pleiotropy_category": locus_cat,
            "evidence_tier": r.get("best_evidence_tier") or r.get("evidence_tier", ""),
            "cardiorenal_direction": r.get("cardiorenal_direction", ""),
            "cross_platform_status": r.get("cross_platform_status", ""),
            "primary_platform": r.get("exposure_source", ""),
            "ensembl_id": ens_info["ensembl_id"],
            "uniprot_id": uni_info["resolved_uniprot_id"] or u_id,
            "chr": ens_info["chr"],
            "tss_grch38": ens_info["tss_grch38"],
            **uni_info,
            **ot_info,
            "clinical_phase_label": clinical_phase_label,
            "pharmacovigilance_only_flag": pharmacovig_only,
            "auto_db_max_phase": auto_max_phase,
            "curated_pipeline_overlay": curated_overlay_drugs,
            "curated_translational_note": curated_note,
        }

    records = df_unique.to_dict(orient="records")
    if _TEST_HTTP_TRANSPORT is not None or len(records) <= 1:
        annotated_rows = [_annotate_single_record(r) for r in records]
    else:
        with ThreadPoolExecutor(max_workers=min(6, len(records))) as pool:
            annotated_rows = list(pool.map(_annotate_single_record, records))

    if annotated_rows and all(not row.get("ensembl_id") for row in annotated_rows):
        raise RuntimeError("All Ensembl REST lookups failed (network unreachable); aborting incomplete write.")

    df_annot = pd.DataFrame(annotated_rows)
    out_csv = out_dir / "cardiorenal_targets_druggability.csv"
    df_annot.to_csv(out_csv, index=False)

    stage3_genes = [row["gene_symbol"] for row in annotated_rows]
    secreted_genes = [
        row["gene_symbol"]
        for row in annotated_rows
        if "Secreted" in str(row.get("secretome_classification", ""))
    ]
    drugged_genes = [
        row["gene_symbol"]
        for row in annotated_rows
        if int(row.get("max_clinical_trial_phase") or 0) >= 1 and not row.get("pharmacovigilance_only_flag")
    ]

    stage3_summary = {
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "selection_tier": selection_tier_note,
        "candidate_gene_count": len(stage3_genes),
        "secreted_or_shed_gene_count": len(secreted_genes),
        "clinical_stage_drugged_gene_count": len(drugged_genes),
        "stage3_genes": stage3_genes,
        "secreted_or_shed_genes": secreted_genes,
        "clinical_stage_drugged_genes": drugged_genes,
        "stage3_cli_genes_arg": ",".join(stage3_genes),
        "recommended_stage3_command": (
            f"./.venv/bin/python src/python/omics/fetch_omics_lightweight.py "
            f"--stage 3 --genes {','.join(stage3_genes)} --engine aria2c"
            if stage3_genes
            else ""
        ),
        "druggability_table_csv": str(out_csv),
        "targets": annotated_rows,
    }

    out_json = out_dir / "mr_summary_for_stage3.json"
    out_json.write_text(json.dumps(stage3_summary, indent=2, ensure_ascii=False), encoding="utf-8")
    return stage3_summary


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Annotate cardiorenal MR candidate targets via Ensembl/UniProt/OpenTargets.")
    p.add_argument(
        "--candidates-csv",
        type=Path,
        default=PROJECT_ROOT / "outputs" / "omics" / "mr" / "cardiorenal_candidate_targets.csv",
    )
    p.add_argument(
        "--full-mr-csv",
        type=Path,
        default=PROJECT_ROOT / "outputs" / "omics" / "mr" / "proteome_mr_full_results.csv",
    )
    p.add_argument("--out-dir", type=Path, default=PROJECT_ROOT / "outputs" / "omics" / "mr")
    p.add_argument("--ensembl-base", type=str, default="https://rest.ensembl.org")
    p.add_argument("--uniprot-base", type=str, default="https://rest.uniprot.org")
    p.add_argument("--ot-graphql-url", type=str, default="https://api.platform.opentargets.org/api/v4/graphql")
    args = p.parse_args(argv)

    res = annotate_candidates(
        candidates_csv=args.candidates_csv,
        full_mr_csv=args.full_mr_csv,
        out_dir=args.out_dir,
        ensembl_base=args.ensembl_base,
        uniprot_base=args.uniprot_base,
        ot_graphql_url=args.ot_graphql_url,
    )
    print(
        json.dumps(
            {
                "candidate_gene_count": res["candidate_gene_count"],
                "secreted_or_shed_gene_count": res["secreted_or_shed_gene_count"],
                "clinical_stage_drugged_gene_count": res["clinical_stage_drugged_gene_count"],
                "stage3_cli_genes_arg": res["stage3_cli_genes_arg"],
                "output_json": str(args.out_dir / "mr_summary_for_stage3.json"),
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
