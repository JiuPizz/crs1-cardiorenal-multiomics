"""Generate a 60-patient synthetic CSICU workbook that is structurally identical to the real template.

* Double header (rows 1-4 Chinese title/labels/units/instructions, row 5 English names).
* 56 / 31 template columns (12 / 2 non-analytic extra columns, incl. free-text remarks).
* 3 template demo rows with the built-in demo timestamps at the top of sheet 01.
* Longitudinal 0-72h trajectories simulated *from the frozen MIMIC-IV multlcmm model itself*
  (latent process -> link -> inverse Z-score -> inverse transform) so that frozen posterior
  classification is meaningful on the mock cohort.
* Formula columns are written as live Excel formulas without cached values (exactly what
  pandas sees when WPS/Excel never refreshed the cache -> NaN), plus deliberately stale caches.
* Mixed record statuses, cmH2O CVP entries, missing MAP/net-balance direct values, etc.

All values are purely synthetic (no real patient information).
"""

from __future__ import annotations

import argparse
import json
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill

from .schema import (
    DEMO_INTIMES, LONG_REQUIRED, MAIN_REQUIRED, MOCK_XLSX, REPO_ROOT, SHEET_LONG, SHEET_MAIN,
    STATUS_EXCLUDED, STATUS_PENDING, STATUS_VERIFIED, WINDOW_HOUR_MID, WINDOW_LABELS,
)

FROZEN_LCMM_JSON = REPO_ROOT / "outputs" / "aggregates" / "lcmm_summary.json"

MAIN_EXTRA = [
    "nyha_class", "diabetes", "hypertension", "prior_mi", "egfr_ckdepi_baseline", "hb_baseline_gdl",
    "albumin_baseline_gl", "redo_sternotomy", "euroscore_ii", "data_entry_by", "verify_date", "remarks_free_text",
]
LONG_EXTRA = ["data_quality_flag", "window_remark"]
_DT_COLS = {"icu_intime", "icu_outtime", "crrt_start_time", "outcome_datetime"}


def _load_frozen(path: Path = FROZEN_LCMM_JSON) -> dict:
    s = json.loads(path.read_text(encoding="utf-8"))
    b = s["frozen_model_coefficients"]
    return {
        "pri_logits": np.array([b["intercept class1"], b["intercept class2"], 0.0]),
        "beta": np.array([
            [0.0, b["time_12h class1"], b["time_12h_sq class1"]],
            [b["intercept class2.1"], b["time_12h class2"], b["time_12h_sq class2"]],
            [b["intercept class3"], b["time_12h class3"], b["time_12h_sq class3"]],
        ]),
        "se": np.array([b["std.err 1"], b["std.err 2"], b["std.err 3"], b["std.err 4"]]),
        "L1": np.array([b["Linear 1"], b["Linear 1.1"], b["Linear 1.2"], b["Linear 1.3"]]),
        "L2": np.array([b["Linear 2"], b["Linear 2.1"], b["Linear 2.2"], b["Linear 2.3"]]),
        "std": s["frozen_standardization"],
    }


def _simulate_window_markers(rng: np.random.Generator, fz: dict, raw_class: int) -> dict:
    t = np.arange(6) / 6.0
    lam = fz["beta"][raw_class] @ np.vstack([np.ones(6), t, t ** 2]) + rng.normal()
    y = {}
    for k, key in enumerate(["y_scr", "y_uo", "y_fb", "y_map"]):
        y[key] = fz["L1"][k] + fz["L2"][k] * (lam + rng.normal(0, fz["se"][k], 6))
    st = fz["std"]

    def inv(z, p):
        return z * p["post_winsor_sd"] + p["post_winsor_mean"]

    scr_mgdl = np.exp(inv(+y["y_scr"], st["creatinine"]))
    uo = np.clip(np.expm1(inv(-y["y_uo"], st["urine_output"])), 0, 9000)
    fb = 500.0 * np.sinh(inv(+y["y_fb"], st["net_fluid_balance"]))
    mp = np.clip(inv(-y["y_map"], st["map"]), 40, 130)
    return {"scr_mgdl": np.clip(scr_mgdl, 0.3, 12.0), "uo": uo, "fb": np.clip(fb, -6000, 9000), "map": mp}


def _fmt(dt: datetime) -> str:
    return dt.strftime("%Y-%m-%d %H:%M")


def build_mock_records(n_patients: int = 60, seed: int = 20261211) -> tuple[list[dict], list[dict]]:
    rng = np.random.default_rng(seed)
    fz = _load_frozen()
    # raw lcmm class index -> severity-ordered label: raw2 -> Class 1, raw3 -> Class 2, raw1 -> Class 3
    raw_by_ordered = {1: 1, 2: 2, 3: 0}
    ordered = rng.choice([1, 2, 3], size=n_patients, p=[0.55, 0.15, 0.30])

    main_rows, long_rows = [], []
    # ---- 3 template demo rows (must be auto-removed) --------------------------------------------
    for j, ts in enumerate(DEMO_INTIMES):
        pid = f"示例-{j + 1:03d}"
        intime = datetime.strptime(ts, "%Y-%m-%d %H:%M")
        main_rows.append({
            "patient_id": pid, "record_status": STATUS_PENDING, "icu_intime": ts,
            "icu_outtime": _fmt(intime + timedelta(hours=96)), "age_yr": 66, "sex": "男", "weight_kg": 70,
            "primary_crs_risk_dx": "急性心衰", "cardiogenic_shock": "否", "surgery_type": "CABG",
            "cpb_time_min": 100, "excl_esrd_transplant": 0, "baseline_ckd": 0, "eligibility_status": "示例",
            "pre_icu_7d_min_scr_umol": 90, "non_renal_sofa": 5, "baseline_lactate": 2.0, "mcs_support": "无",
            "established_aki_0_24h": 0, "kdigo_stage_48h": 0, "kdigo_stage_7d": 0, "pure_scr_aki_stage23": 0,
            "crrt_any": 0, "vital_status_28d": "存活", "outcome_datetime": _fmt(intime + timedelta(hours=672)),
            "final_scr_28d_umol": 85, "remarks_free_text": "模板演示行，请勿删除",
        })
        for w in range(6):
            long_rows.append({"patient_id": pid, "window_idx": w, "window_label": WINDOW_LABELS[w],
                              "hour_mid": WINDOW_HOUR_MID[w], "scr_umol": 90 + w, "urine_ml_12h": 800,
                              "fluid_in_ml_12h": 1500, "other_out_ml_12h": 200, "map_direct_mmhg": 75,
                              "cvp_raw": 10, "cvp_unit": "mmHg", "vis_score": 5})

    surg_choices = ["CABG", "主动脉瓣置换(AVR)", "二尖瓣成形(MVP)", "CABG+MVR", "Bentall", "主动脉夹层孙氏手术",
                    "心脏移植", "非手术（内科转入）"]
    surg_p = [0.32, 0.14, 0.10, 0.12, 0.08, 0.08, 0.04, 0.12]

    for i in range(n_patients):
        cls = int(ordered[i])
        pid = f"CS-M{i + 1:04d}"
        intime = datetime(2024, 1, 1, 0, 0) + timedelta(minutes=int(rng.integers(0, 700 * 24 * 60)))
        mk = _simulate_window_markers(rng, fz, raw_by_ordered[cls])
        age = int(np.clip(rng.normal(64, 11), 19, 90))
        weight = float(np.round(np.clip(rng.normal(68, 12), 40, 120), 1))
        los = float(rng.uniform(30, 400))

        status = STATUS_VERIFIED
        elig = "符合纳入"
        esrd = 0
        if i in (5, 17, 33, 47):
            status = STATUS_PENDING  # forgot to update status but data complete -> must be included
        if i in (8, 21, 40, 52):
            status = ""              # blank status, complete data -> included
        if i in (11, 29):
            status = STATUS_EXCLUDED
        if i == 13:
            age = 17
        if i == 24:
            los = 18.0
        if i == 36:
            esrd = 1

        base_mgdl = float(mk["scr_mgdl"][0] * rng.uniform(0.7, 1.0))
        base_umol = base_mgdl * 88.4
        r = rng.random()
        pre7 = base_umol if r < 0.6 else None
        s06 = (base_umol if r >= 0.6 and r < 0.9 else base_umol * rng.uniform(1.0, 1.2)) if r >= 0.6 else (
            base_umol * rng.uniform(1.0, 1.3) if rng.random() < 0.5 else None)
        s624 = base_umol if r >= 0.9 else base_umol * rng.uniform(1.0, 1.4)
        if r >= 0.9:
            s06 = None

        shock = int(rng.random() < [0.25, 0.45, 0.6][cls - 1])
        lcos = rng.random() < 0.3
        dx = "心源性休克" if shock else ("低心排综合征(LCOS)" if lcos else "急性心衰")
        mcs = rng.choice(["无", "IABP", "VA-ECMO", "IABP+ECMO"], p=[[0.75, 0.18, 0.05, 0.02], [0.55, 0.3, 0.1, 0.05], [0.4, 0.35, 0.15, 0.1]][cls - 1])
        surg = rng.choice(surg_choices, p=surg_p)
        cpb = None if "非手术" in surg else float(np.round(rng.normal([95, 120, 150][cls - 1], 35), 0))

        peak48 = float(np.max(mk["scr_mgdl"][:4]))
        rise = peak48 - base_mgdl
        ratio = peak48 / base_mgdl
        kd48 = 3 if ratio >= 3 else 2 if ratio >= 2 else 1 if (ratio >= 1.5 or rise >= 0.3) else 0
        kd7 = int(min(3, kd48 + (rng.random() < 0.25)))
        aki24 = int(max(mk["scr_mgdl"][:2]) - base_mgdl >= 0.3 or max(mk["scr_mgdl"][:2]) / base_mgdl >= 1.5)

        crrt = rng.random() < [0.06, 0.18, 0.40][cls - 1]
        crrt_onset = float(rng.choice([rng.uniform(10, 72), rng.uniform(74, 400)], p=[0.4, 0.6])) if crrt else None
        died = rng.random() < [0.07, 0.15, 0.30][cls - 1]
        t_death = float(rng.uniform(30, 660)) if died else None
        if died and crrt and crrt_onset is not None and t_death < crrt_onset:
            t_death = crrt_onset + float(rng.uniform(12, 120))
            if t_death > 670:
                died, t_death = False, None
        t_out = t_death if died else 672.0
        final_scr = base_umol * (rng.uniform(2.0, 3.0) if (cls == 3 and rng.random() < 0.3) else rng.uniform(0.8, 1.6))
        lact = None if rng.random() < 0.12 else float(np.round(rng.lognormal(np.log([1.8, 2.5, 3.4][cls - 1]), 0.4), 1))

        row = {
            "patient_id": pid, "record_status": status, "icu_intime": _fmt(intime),
            "icu_outtime": _fmt(intime + timedelta(hours=los)),
            "icu_los_hr": f"=ROUND((D{{r}}-C{{r}})*24,1)",  # live formula, no cache
            "age_yr": age, "sex": rng.choice(["男", "女", "M", "F"], p=[0.45, 0.25, 0.2, 0.1]), "weight_kg": weight,
            "primary_crs_risk_dx": dx, "cardiogenic_shock": rng.choice(["是", 1]) if shock else rng.choice(["否", 0]),
            "surgery_type": surg, "cpb_time_min": cpb, "excl_esrd_transplant": esrd,
            "baseline_ckd": int(rng.random() < 0.2), "eligibility_status": elig,
            "pre_icu_7d_min_scr_umol": None if pre7 is None else round(pre7, 1),
            "icu_0_6h_min_scr_umol": None if s06 is None else round(s06, 1),
            "icu_6_24h_first_scr_umol": round(s624, 1),
            "baseline_scr_umol": "=IF(P{r}<>\"\",P{r},IF(Q{r}<>\"\",Q{r},R{r}))",
            "baseline_scr_mgdl": "=S{r}/88.4", "baseline_scr_source": None,
            "non_renal_sofa": int(np.clip(rng.normal([5, 7, 9][cls - 1], 2.2), 0, 18)),
            "baseline_lactate": lact, "lactate_missing": "=IF(W{r}=\"\",1,0)",
            "baseline_np_pgml": float(np.round(rng.lognormal(np.log([3000, 5500, 9000][cls - 1]), 0.7), 0)),
            "baseline_lvef_pct": float(np.round(np.clip(rng.normal([48, 40, 33][cls - 1], 10), 10, 75), 0)),
            "mcs_support": mcs, "established_aki_0_24h": aki24, "kdigo_stage_48h": kd48, "kdigo_stage_7d": kd7,
            "pure_scr_aki_stage23": int(kd7 >= 2), "crrt_any": int(crrt),
            "crrt_start_time": _fmt(intime + timedelta(hours=crrt_onset)) if crrt else None,
            "crrt_onset_hr": 999 if crrt and rng.random() < 0.3 else None,  # stale cache on purpose
            "vital_status_28d": "死亡" if died else "存活",
            "outcome_datetime": _fmt(intime + timedelta(hours=t_out)),
            "final_scr_28d_umol": round(final_scr, 1),
            "nyha_class": int(rng.integers(2, 5)), "diabetes": int(rng.random() < 0.3),
            "hypertension": int(rng.random() < 0.55), "prior_mi": int(rng.random() < 0.2),
            "egfr_ckdepi_baseline": float(np.round(rng.uniform(25, 100), 0)),
            "hb_baseline_gdl": float(np.round(rng.normal(11.5, 1.8), 1)),
            "albumin_baseline_gl": float(np.round(rng.normal(34, 5), 1)), "redo_sternotomy": int(rng.random() < 0.1),
            "euroscore_ii": float(np.round(rng.lognormal(np.log(5), 0.6), 2)), "data_entry_by": "合成数据",
            "verify_date": "2026-12-01", "remarks_free_text": "SYNTHETIC — 合成测试病例，非真实患者",
        }
        main_rows.append(row)

        cvp_cmh2o = rng.random() < 0.3
        for w in range(6):
            scr_umol = float(mk["scr_mgdl"][w] * 88.4)
            urine = float(mk["uo"][w])
            fb = float(mk["fb"][w])
            other = float(np.round(rng.uniform(80, 400), 0))
            fin = max(0.0, urine + other + fb)
            mp = float(mk["map"][w])
            dbp = mp - rng.uniform(10, 18)
            sbp = 3 * mp - 2 * dbp
            cvp = float(np.clip(rng.normal([9, 12, 14][cls - 1], 3), 2, 25))
            lr = {
                "patient_id": pid, "window_idx": w, "window_label": WINDOW_LABELS[w], "hour_mid": WINDOW_HOUR_MID[w],
                "scr_umol": None if rng.random() < 0.06 else round(scr_umol, 1),
                "scr_mgdl": "=E{r}/88.4", "log_scr": "=LN(F{r})",
                "urine_ml_12h": None if rng.random() < 0.05 else round(urine, 0),
                "uo_ml_kg_h": None, "log1p_uo": "=LN(H{r}+1)",
                "fluid_in_ml_12h": round(fin, 0), "other_out_ml_12h": other,
                "net_fb_direct_ml": None if rng.random() < 0.4 else round(fb, 0),
                "net_fb_ml_12h": "=IF(M{r}<>\"\",M{r},K{r}-H{r}-L{r})", "asinh_fb": "=ASINH(N{r}/500)",
                "map_direct_mmhg": None if rng.random() < 0.35 else round(mp, 0),
                "sbp_opt_mmhg": round(sbp, 0), "dbp_opt_mmhg": round(dbp, 0),
                "map_mmhg": "=IF(P{r}<>\"\",P{r},(Q{r}+2*R{r})/3)",
                "cvp_raw": None if rng.random() < 0.15 else round(cvp * (1.36 if cvp_cmh2o else 1.0), 1),
                "cvp_unit": "cmH2O" if cvp_cmh2o else "mmHg", "cvp_mmhg": None, "rpp_mmhg": None,
                "iv_furosemide_eq_mg": float(rng.choice([0, 20, 40, 80, 120], p=[0.3, 0.25, 0.25, 0.15, 0.05])),
                "acetazolamide_01": int(rng.random() < 0.05),
                "vis_score": float(np.round(np.clip(rng.lognormal(np.log([6, 12, 20][cls - 1]), 0.6), 0, 120), 1)),
                "mech_vent_01": int(rng.random() < [0.4, 0.6, 0.75][cls - 1] - 0.08 * w),
                "art_ph": float(np.round(rng.normal(7.38, 0.06), 2)), "bicarb_mmol": float(np.round(rng.normal(23, 3), 1)),
                "data_quality_flag": "OK", "window_remark": "合成",
            }
            long_rows.append(lr)

    # ---- 2 blank template rows (pending, no data) -> must be dropped as empty --------------------
    for j in range(2):
        main_rows.append({"patient_id": f"待录入-{j + 1:03d}", "record_status": STATUS_PENDING})
    return main_rows, long_rows


def _write_sheet(ws, columns: list[str], rows: list[dict], title: str) -> None:
    ws.append([title] + [None] * (len(columns) - 1))
    ws.append([f"中文变量名_{c}" for c in columns])
    ws.append(["单位/编码" for _ in columns])
    ws.append(["填写说明：请按第5行英文变量名录入，公式列请勿手动覆盖" if i == 0 else None for i, _ in enumerate(columns)])
    ws.append(columns)
    hdr_fill = PatternFill("solid", fgColor="DDEBF7")
    for cell in ws[5]:
        cell.font = Font(bold=True)
        cell.fill = hdr_fill
    col_letter = {}
    from openpyxl.utils import get_column_letter
    for idx, c in enumerate(columns, start=1):
        col_letter[c] = get_column_letter(idx)
    for row_i, rec in enumerate(rows, start=6):
        out = []
        for c in columns:
            v = rec.get(c)
            if isinstance(v, str) and v.startswith("="):
                v = v.replace("{r}", str(row_i)).replace("{{r}}", str(row_i))
            elif c in _DT_COLS and isinstance(v, str) and row_i % 2 == 0:
                v = datetime.strptime(v, "%Y-%m-%d %H:%M")  # mix native datetime cells & text
            if isinstance(v, (np.integer,)):
                v = int(v)
            elif isinstance(v, (np.floating,)):
                v = float(v)
            elif isinstance(v, np.str_):
                v = str(v)
            out.append(v)
        ws.append(out)


def write_mock_workbook(path: Path = MOCK_XLSX, n_patients: int = 60, seed: int = 20261211) -> Path:
    main_rows, long_rows = build_mock_records(n_patients, seed)
    main_cols = MAIN_REQUIRED + MAIN_EXTRA
    long_cols = LONG_REQUIRED + LONG_EXTRA
    assert len(main_cols) == 56 and len(long_cols) == 31
    wb = Workbook()
    ws1 = wb.active
    ws1.title = SHEET_MAIN
    _write_sheet(ws1, main_cols, main_rows, "CSICU CRS-1 外部验证 — 01 患者基线与结局主表（SYNTHETIC MOCK）")
    ws2 = wb.create_sheet(SHEET_LONG)
    _write_sheet(ws2, long_cols, long_rows, "CSICU CRS-1 外部验证 — 02 0至72h六窗口动态纵表（SYNTHETIC MOCK）")
    path.parent.mkdir(parents=True, exist_ok=True)
    wb.save(path)
    return path


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=str(MOCK_XLSX))
    ap.add_argument("--n", type=int, default=60)
    ap.add_argument("--seed", type=int, default=20261211)
    a = ap.parse_args()
    p = write_mock_workbook(Path(a.out), a.n, a.seed)
    print(f"[CSICU-Mock] wrote synthetic workbook ({a.n} synthetic patients + 3 demo rows + 2 blank rows): {p}")


if __name__ == "__main__":
    main()
