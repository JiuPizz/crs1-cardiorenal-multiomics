"""Check the shape of a prepared estimator input in memory. No file or database loader."""
from math import isfinite

def validate(frame, paired=False):
    required = ["cluster", "path", "r1", "A72_st", "A72_tm"]
    if paired:
        required += ["i", "one"]
    if frame is None:
        raise ValueError("No approved input. Prepare the restricted analysis frame locally.")
    if list(frame.columns) != required or frame.empty:
        raise ValueError("Unexpected fields, field order or empty input.")
    if not all(isfinite(v) for v in frame.cluster) or frame.cluster.nunique() < 2:
        raise ValueError("At least two finite cluster keys are required.")
    if not (frame.path.isin([1, 2, 3] if paired else [0, 1, 2, 3]).all()
            and frame.r1.isin([1, 2, 3]).all() and frame.A72_st.isin([0, 1, 2]).all()
            and frame.A72_tm.notna().all() and frame.A72_tm.between(0.05, 600).all()):
        raise ValueError("Unexpected pathway, class, status or time.")
    if paired:
        if frame.i.isna().any() or not frame.i.is_unique or not frame.one.dropna().isin([1, 2, 3]).all():
            raise ValueError("Unexpected temporary key or single-marker label.")
    return True

if __name__ == "__main__":
    try:
        validate(None)
    except ValueError as exc:
        print(exc)
        raise SystemExit(2)
