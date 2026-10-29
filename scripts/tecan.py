"""
Shared reader for Tecan i-control kinetic exports.

Both analysis scripts in this folder start from the same kind of file, so the
parsing, the time-axis repair and the blank correction live here and are
imported rather than copied. If a future export behaves differently, this is
the only file that needs to change.

    growth_curves.py   synthetic_lethal_tecan_8-29-26.xlsx  (30 C, 74 h)
    dose_response.py   12_23_26_37deg_Fk506.xlsx            (37 C, 49 h)

THE TIME-AXIS PROBLEM, which is why reconstruct_time() exists
    The 'Time [s]' row written by this instrument is not monotonic. It counts
    up normally and then, partway through a long run, jumps to a large
    negative number and resumes counting up from there. Both exports in this
    folder contain exactly one such jump. Plotted as written, the curves fold
    back on themselves.

    The read interval is constant across the discontinuity, so the fix is to
    ignore the recorded values and rebuild the axis from the interval. See
    reconstruct_time() for the details.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

PLATE_ROWS = "ABCDEFGH"
PLATE_COLS = range(1, 13)


def well_ids() -> list[str]:
    """A1, A2, ... H11, H12 in row-major order."""
    return [f"{r}{c}" for r in PLATE_ROWS for c in PLATE_COLS]


def load_plate(xlsx: Path | str, sheet: str = "Sheet2") -> tuple[np.ndarray, pd.DataFrame]:
    """Pull the kinetic block out of a Tecan i-control export.

    The export prefixes the data with a variable-length instrument header, so
    the block is located by its row labels ('Time [s]', then one row per well)
    rather than by hard-coded row numbers. That way it survives a different
    number of header lines.

    Returns
        times_raw : the time row exactly as written in the file, including
                    whatever discontinuity it contains. Pass it through
                    reconstruct_time() before using it.
        od        : wells x cycles frame of OD600, indexed A1 ... H12.
    """
    raw = pd.read_excel(xlsx, sheet_name=sheet, header=None, dtype=object)
    labels = raw.iloc[:, 0]

    time_rows = labels[labels == "Time [s]"].index
    if len(time_rows) != 1:
        raise SystemExit(f"expected exactly one 'Time [s]' row, found {len(time_rows)}")
    times_raw = pd.to_numeric(raw.iloc[time_rows[0], 1:], errors="coerce").dropna()
    n_cycles = len(times_raw)

    wells = well_ids()
    index = {lab: i for i, lab in labels.items() if lab in set(wells)}
    missing = [w for w in wells if w not in index]
    if missing:
        raise SystemExit(f"wells absent from the export: {missing}")

    od = pd.DataFrame(
        [pd.to_numeric(raw.iloc[index[w], 1 : n_cycles + 1],
                       errors="coerce").to_numpy() for w in wells],
        index=wells,
    )
    if od.isna().any().any():
        bad = od.index[od.isna().any(axis=1)].tolist()
        raise SystemExit(f"non-numeric OD values in wells: {bad}")

    od.columns = range(n_cycles)
    return times_raw.to_numpy(dtype=float), od


def reconstruct_time(times_raw: np.ndarray) -> tuple[np.ndarray, float, int]:
    """Rebuild the time axis from the read interval.

    The recorded values are discarded in favour of cycle_index * interval,
    with the interval taken as the median of the positive first differences.
    Using the median rather than the first difference makes this robust to any
    number of discontinuities and to the occasional missed read.

    Returns time in hours, the interval in seconds, and the number of backward
    jumps that were repaired (reported so a run that was fine is not silently
    treated as if it had been patched).
    """
    diffs = np.diff(times_raw)
    positive = diffs[diffs > 0]
    if positive.size == 0:
        raise SystemExit("time row never increases; cannot infer a read interval")

    interval_s = float(np.median(positive))
    n_breaks = int((diffs < 0).sum())
    time_h = np.arange(len(times_raw)) * interval_s / 3600.0
    return time_h, interval_s, n_breaks


def subtract_blanks(od: pd.DataFrame,
                    blank_wells: list[str]) -> tuple[pd.DataFrame, dict]:
    """Subtract the mean of the blank wells at each timepoint from every well.

    Per-timepoint rather than a single constant, so drift in the medium itself
    is removed rather than baked in. Averaging over all the blank wells makes
    the correction robust to one bad blank.

    Returns the corrected frame and a dict of QC numbers describing the blanks
    themselves, which belongs in the report of whatever script called this.
    """
    if not blank_wells:
        raise SystemExit("no blank wells given")

    blanks = od.loc[blank_wells]
    blank_mean = blanks.mean(axis=0)

    stats = {
        "n_blank_wells": len(blank_wells),
        "blank_mean_t0": float(blank_mean.iloc[0]),
        "blank_mean_end": float(blank_mean.iloc[-1]),
        "blank_drift": float(blank_mean.iloc[-1] - blank_mean.iloc[0]),
        "blank_sd_across_wells_end": float(blanks.iloc[:, -1].std()),
    }
    return od.sub(blank_mean, axis=1), stats
