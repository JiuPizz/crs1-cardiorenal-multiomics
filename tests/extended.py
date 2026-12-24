"""Generated measurements and labels only. Requires no file-based input."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import staging as stage
from validate_contract import validate

def check_path(scr, ml, expected):
    t = np.arange(1., 25.)
    x = stage.scr_channel_v5(np.array([72.]), np.array([scr]), 1.)
    y = stage.uo_channel_v5(t, np.full(len(t), ml), 70.)
    combined = stage.combine_kdigo_v5(x, y)
    assert combined["kd72s"] == 3
    assert combined["kd72s_pathway_dir"] == expected

def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_path(1., 10., "uo_only")
    check_path(3., 80., "scr_only")
    check_path(3., 10., "both")
    x = stage.scr_channel_v5(np.array([72.]), np.array([3.]), 1.)
    empty = stage.uo_channel_v5(np.array([]), np.array([]), 70.)
    one = stage.combine_kdigo_v5(x, empty)
    assert not empty["uo_eval"] and one["kd72s_pathway_dir"] == "scr_stage_uo_not_assessable"
    print("PASS three mutually exclusive pathways and incomplete urine assessment")
    d = pd.DataFrame(dict(cluster=[1, 2], path=[1, 3], r1=[1, 3],
                          A72_st=[1, 2], A72_tm=[.05, 600.]))
    assert validate(d) and validate(d.assign(i=[1, 2], one=[np.nan, 1.]), True)
    for frame in [None, d.iloc[:0], d.assign(path=9), d.assign(A72_tm=601),
                  d.assign(cluster=1), d.assign(A72_st=-1), d.assign(extra=1)]:
        try:
            validate(frame)
        except ValueError:
            continue
        raise AssertionError("Expected a rejected frame")
    print("PASS no-input guard and input validation")

if __name__ == "__main__":
    main()
