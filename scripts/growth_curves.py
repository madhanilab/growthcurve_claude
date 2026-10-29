#!/usr/bin/env python
"""
Growth curves from a Tecan i-control kinetic export.

No curve fitting, no smoothing, no modelling. Every line plotted is measured
OD600 minus the blank; every band is +/-1 SD across replicate wells. If a
figure shows a feature, that feature is in the data.

Reading, time-axis repair and blank subtraction are shared with the other
analysis in this folder and live in tecan.py.

PIPELINE
    1. read the kinetic block out of the Tecan .xlsx          [tecan.py]
    2. reconstruct the time axis (the export's own time row is corrupt --
       see tecan.reconstruct_time for the details and the repair)
    3. truncate to TRUNCATE_H hours
    4. map wells to strains via the plate key
    5. subtract the per-timepoint mean of the blank wells       [tecan.py]
    6. write the processed data, a QC report, and the figures

INPUTS
    synthetic_lethal_tecan_8-29-26.xlsx   Tecan i-control kinetic export
    strain_key.csv                        8 rows (a-h) x 12 cols, well -> strain

OUTPUTS
    run/processed/od_blank_subtracted.csv tidy long form, one row per well-time
    run/processed/strain_summary.csv      mean and SD per strain per timepoint
    run/qc_report.txt                     every derived number this run used
    run/figures/*.svg                     see build_figures()

NOTE  run/processed/ holds the FULL time course; TRUNCATE_H applies to figures only,
      so downstream fitting can choose its own window from the same tables.

REQUIRES
    numpy, pandas, matplotlib, openpyxl

RUN
    python scripts/growth_curves.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

from tecan import load_plate, reconstruct_time, subtract_blanks, well_ids

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# --------------------------------------------------------------------------
# Typography and output format
#
# Figures are written as SVG with Arial throughout, including the mathtext
# used for subscripts and the log2 tick labels -- otherwise mathtext would
# quietly render in matplotlib's own font and the figure would mix typefaces.
#
# svg.fonttype "none" writes text as text rather than converting it to
# outlines, so labels stay selectable and editable in Illustrator or Inkscape.
# The trade-off is that the font is resolved by whatever opens the file: the
# machine viewing it needs Arial, or it will substitute. Switch this to "path"
# if you need the file to look identical everywhere and don't mind that the
# text is no longer editable.
# --------------------------------------------------------------------------

FONT = "Arial"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": [FONT, "Liberation Sans", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": FONT,
    "mathtext.it": f"{FONT}:italic",
    "mathtext.bf": f"{FONT}:bold",
    "svg.fonttype": "none",
})


def check_font(name: str = FONT) -> None:
    """Warn if the requested font is missing rather than silently substituting."""
    from matplotlib import font_manager

    installed = {f.name for f in font_manager.fontManager.ttflist}
    if name not in installed:
        print(f"  WARNING: {name} is not installed; matplotlib will substitute "
              f"a fallback and the figures will not be in {name}")


# --------------------------------------------------------------------------
# Configuration -- everything that changes between plates lives here.
# --------------------------------------------------------------------------

HERE = Path(__file__).resolve().parent
REPO = HERE.parent  # scripts/ -> repo root; inputs in data/, outputs in run/

XLSX = REPO / "data" / "synthetic_lethal_tecan_8-29-26.xlsx"
SHEET = "Sheet2"
KEY = REPO / "data" / "strain_key.csv"

TRUNCATE_H = 36.0  # curves are cut here; the run itself is ~74 h
LOG_FLOOR = 0.01  # below this, blank-subtracted OD is reader noise not growth

PLATE_ROWS = "ABCDEFGH"
PLATE_COLS = range(1, 13)

BLANK_LABEL = "blank"
WT_LABEL = "WT"

# Single mutants, in the order they should appear in legends.
SINGLES = ["mkk2", "mpk1", "cdc50", "cps1", "cps2", "tsp2"]

# Double-mutant panel grid: rows are the first gene, columns the second.
GRID_ROWS = ["mkk2", "mpk1", "cdc50"]
GRID_COLS = ["cps1", "cps2", "tsp2"]

# Colourblind-safe: blues, golds and greys only. No red-green contrasts.
STRAIN_COLOURS = {
    "WT": "#4d4d4d",
    "mkk2": "#08519c",
    "mpk1": "#3182bd",
    "cdc50": "#6baed6",
    "cps1": "#8c6d00",
    "cps2": "#d9a400",
    "tsp2": "#f0cf65",
}

# In a double-mutant panel every curve plays a fixed role, so the legend can be
# generic and the grid position tells you which single is which. The double is
# black and heaviest -- it is the curve the panel exists to show.
ROLE_COLOURS = {"WT": "#9e9e9e", "mutA": "#2171b5", "mutB": "#d9a400", "mutAB": "#000000"}
ROLE_WIDTHS = {"WT": 1.1, "mutA": 1.1, "mutB": 1.1, "mutAB": 1.9}
ROLE_ORDER = ["WT", "mutA", "mutB", "mutAB"]





# --------------------------------------------------------------------------
# Plate key -- maps wells to strains for THIS experiment
# --------------------------------------------------------------------------


def load_strain_key(path: Path) -> pd.Series:
    """well id -> strain name, from the 8 x 12 plate key."""
    key = pd.read_csv(path, index_col=0, encoding="utf-8-sig", dtype=str)
    key.index = [str(i).strip().upper() for i in key.index]
    key.columns = [str(c).strip() for c in key.columns]

    mapping = {}
    for well in well_ids():
        row, col = well[0], well[1:]
        try:
            mapping[well] = str(key.loc[row, col]).strip()
        except KeyError as exc:
            raise SystemExit(f"plate key has no entry for well {well}") from exc

    return pd.Series(mapping, name="strain")


def classify(strain: str) -> str:
    """blank / WT / single / double."""
    if strain == BLANK_LABEL:
        return "blank"
    if strain == WT_LABEL:
        return "WT"
    return "double" if "-" in strain else "single"



# --------------------------------------------------------------------------
# Tidy frames
# --------------------------------------------------------------------------


def build_tidy(od_bs: pd.DataFrame, od_raw: pd.DataFrame, time_h: np.ndarray,
               strains: pd.Series) -> pd.DataFrame:
    """One row per well per timepoint, blanks excluded.

    Carries both the blank-subtracted OD and the raw reading. Downstream tools
    that do their own background correction (growthcurver's default, for one)
    need the raw values, and keeping them here means nobody has to re-parse
    the Tecan export to get them.
    """
    keep = [w for w in od_bs.index if strains[w] != BLANK_LABEL]

    def melt(frame: pd.DataFrame, value_name: str) -> pd.DataFrame:
        f = frame.loc[keep].copy()
        f.columns = time_h
        f.index.name = "well"
        out = f.reset_index().melt(id_vars="well", var_name="time_h",
                                   value_name=value_name)
        # melt carries the column labels through as objects; make them numeric
        out["time_h"] = out["time_h"].astype(float)
        out[value_name] = out[value_name].astype(float)
        return out

    tidy = melt(od_bs, "od")
    tidy["od_raw"] = melt(od_raw, "od_raw")["od_raw"]
    tidy["strain"] = tidy["well"].map(strains)
    tidy["class"] = tidy["strain"].map(classify)

    # Replicate number, counted off in plate order (A1, A2, ... H12) within
    # each strain, so replicate 1 is always the leftmost well of that strain.
    counts: dict[str, int] = {}
    replicate = {}
    for well in od_bs.index:
        strain = strains[well]
        if strain == BLANK_LABEL:
            continue
        counts[strain] = counts.get(strain, 0) + 1
        replicate[well] = counts[strain]
    tidy["replicate"] = tidy["well"].map(replicate)

    return tidy.sort_values(["strain", "replicate", "time_h"], ignore_index=True)


def summarise(tidy: pd.DataFrame) -> pd.DataFrame:
    """Mean and SD across replicate wells, per strain per timepoint."""
    out = (
        tidy.groupby(["strain", "time_h"])["od"]
        .agg(mean="mean", sd="std", n="size")
        .reset_index()
    )
    return out


# --------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------


def _tidy_axes(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def _band(ax, x, mean, sd, colour, log=False):
    lo, hi = mean - sd, mean + sd
    if log:
        lo = np.maximum(lo, LOG_FLOOR)
        hi = np.maximum(hi, LOG_FLOOR)
    # Left as vector rather than rasterised: an SVG headed for Illustrator
    # should not carry embedded bitmaps, and these bands are single polygons
    # so they cost almost nothing to keep as paths.
    ax.fill_between(x, lo, hi, color=colour, alpha=0.18, linewidth=0)


def plot_singles(summary: pd.DataFrame, out: Path) -> None:
    """WT and the six single mutants, linear and log2 side by side."""
    order = [WT_LABEL] + SINGLES
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))

    for log, ax in zip((False, True), axes):
        for strain in order:
            g = summary[summary["strain"] == strain]
            colour = STRAIN_COLOURS[strain]
            width = 2.2 if strain == WT_LABEL else 1.5
            mean = np.maximum(g["mean"], LOG_FLOOR) if log else g["mean"]
            _band(ax, g["time_h"], g["mean"], g["sd"], colour, log=log)
            ax.plot(g["time_h"], mean, color=colour, lw=width, label=strain,
                    zorder=3 if strain == WT_LABEL else 2)

        ax.set_xlabel("Time (h)")
        ax.set_xlim(0, TRUNCATE_H)
        _tidy_axes(ax)

    axes[0].set_ylabel("OD$_{600}$ (blank-subtracted)")
    axes[0].set_title("Linear", loc="left", fontsize=11)
    axes[1].set_yscale("log", base=2)
    axes[1].set_ylim(LOG_FLOOR, 1.4)
    axes[1].set_ylabel("OD$_{600}$ (blank-subtracted)")
    axes[1].set_title("Log$_2$", loc="left", fontsize=11)
    axes[1].legend(frameon=False, fontsize=9, ncol=2, loc="lower right")

    fig.suptitle(
        "WT and single mutants, mean $\\pm$ SD of replicate wells",
        x=0.01, ha="left", fontsize=12,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    # no dpi= for SVG: it would scale the document's nominal size away from
    # the physical figsize, so the figure lands oversized in a vector editor.
    fig.savefig(out)
    plt.close(fig)


def plot_replicates(tidy: pd.DataFrame, strains: list[str], out: Path, title: str,
                    ncol: int = 4) -> None:
    """One small panel per strain showing every replicate well individually."""
    nrow = int(np.ceil(len(strains) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(2.6 * ncol, 2.4 * nrow),
                             sharex=True, sharey=True)
    axes = np.atleast_1d(axes).ravel()

    for ax, strain in zip(axes, strains):
        g = tidy[tidy["strain"] == strain]
        colour = STRAIN_COLOURS.get(strain, "#000000")
        for well, w in g.groupby("well"):
            ax.plot(w["time_h"], w["od"], color=colour, lw=0.8, alpha=0.9)
        ax.set_title(strain, fontsize=10)
        ax.set_xlim(0, TRUNCATE_H)
        _tidy_axes(ax)

    for ax in axes[len(strains):]:
        ax.set_visible(False)

    fig.supxlabel("Time (h)", fontsize=10)
    fig.supylabel("OD$_{600}$ (blank-subtracted)", fontsize=10)
    fig.suptitle(title, x=0.01, ha="left", fontsize=12)
    fig.tight_layout(rect=(0.02, 0.02, 1, 0.94))
    # no dpi= for SVG: it would scale the document's nominal size away from
    # the physical figsize, so the figure lands oversized in a vector editor.
    fig.savefig(out)
    plt.close(fig)


def double_panels() -> list[tuple[int, int, str, str, str]]:
    """(row, col, mutA, mutB, double) for each cell of the panel grid."""
    return [
        (i, j, a, b, f"{a}-{b}")
        for i, a in enumerate(GRID_ROWS)
        for j, b in enumerate(GRID_COLS)
    ]


def plot_doubles(summary: pd.DataFrame, out: Path, log: bool = False) -> None:
    """A grid of WT / mutA / mutB / mutAB panels, one per double mutant."""
    known = set(summary["strain"])
    fig, axes = plt.subplots(len(GRID_ROWS), len(GRID_COLS),
                             figsize=(10, 8.5), sharex=True, sharey=True)

    for i, j, mut_a, mut_b, double in double_panels():
        ax = axes[i, j]
        if double not in known:
            raise SystemExit(f"plate key has no wells for double mutant {double!r}")

        for role, strain in (("WT", WT_LABEL), ("mutA", mut_a),
                             ("mutB", mut_b), ("mutAB", double)):
            g = summary[summary["strain"] == strain]
            colour = ROLE_COLOURS[role]
            mean = np.maximum(g["mean"], LOG_FLOOR) if log else g["mean"]
            _band(ax, g["time_h"], g["mean"], g["sd"], colour, log=log)
            ax.plot(g["time_h"], mean, color=colour, lw=ROLE_WIDTHS[role],
                    label=role, zorder=4 if role == "mutAB" else 2)

        ax.set_xlim(0, TRUNCATE_H)
        ax.tick_params(labelsize=9)
        if i == 0:
            ax.set_title(mut_b, fontsize=11)
        if j == len(GRID_COLS) - 1:
            ax.yaxis.set_label_position("right")
            ax.set_ylabel(mut_a, fontsize=11, rotation=270, labelpad=14)

    if log:
        axes[0, 0].set_yscale("log", base=2)
        axes[0, 0].set_ylim(LOG_FLOOR, 1.4)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="center right", frameon=False, fontsize=10)

    scale = "log$_2$" if log else "linear"
    fig.supxlabel("Time (h)", fontsize=11)
    fig.supylabel("OD$_{600}$ (blank-subtracted)", fontsize=11)
    fig.suptitle(
        f"Double mutants against WT and their two single mutants ({scale})\n"
        "mutA = row gene, mutB = column gene; mean $\\pm$ SD of replicate wells",
        x=0.01, ha="left", fontsize=12,
    )
    fig.tight_layout(rect=(0.02, 0.02, 0.9, 0.92))
    # no dpi= for SVG: it would scale the document's nominal size away from
    # the physical figsize, so the figure lands oversized in a vector editor.
    fig.savefig(out)
    plt.close(fig)


def plot_doubles_replicates(tidy: pd.DataFrame, out: Path) -> None:
    """The same grid, but every replicate well drawn individually."""
    fig, axes = plt.subplots(len(GRID_ROWS), len(GRID_COLS),
                             figsize=(10, 8.5), sharex=True, sharey=True)

    for i, j, mut_a, mut_b, double in double_panels():
        ax = axes[i, j]
        for role, strain in (("WT", WT_LABEL), ("mutA", mut_a),
                             ("mutB", mut_b), ("mutAB", double)):
            g = tidy[tidy["strain"] == strain]
            colour = ROLE_COLOURS[role]
            for _, w in g.groupby("well"):
                ax.plot(w["time_h"], w["od"], color=colour, lw=0.7, alpha=0.85,
                        zorder=4 if role == "mutAB" else 2)

        ax.set_xlim(0, TRUNCATE_H)
        ax.tick_params(labelsize=9)
        if i == 0:
            ax.set_title(mut_b, fontsize=11)
        if j == len(GRID_COLS) - 1:
            ax.yaxis.set_label_position("right")
            ax.set_ylabel(mut_a, fontsize=11, rotation=270, labelpad=14)

    handles = [plt.Line2D([], [], color=ROLE_COLOURS[r], lw=2) for r in ROLE_ORDER]
    fig.legend(handles, ROLE_ORDER, loc="center right", frameon=False, fontsize=10)

    fig.supxlabel("Time (h)", fontsize=11)
    fig.supylabel("OD$_{600}$ (blank-subtracted)", fontsize=11)
    fig.suptitle(
        "Double mutant panels, individual replicate wells\n"
        "mutA = row gene, mutB = column gene",
        x=0.01, ha="left", fontsize=12,
    )
    fig.tight_layout(rect=(0.02, 0.02, 0.9, 0.92))
    # no dpi= for SVG: it would scale the document's nominal size away from
    # the physical figsize, so the figure lands oversized in a vector editor.
    fig.savefig(out)
    plt.close(fig)


def build_figures(tidy: pd.DataFrame, summary: pd.DataFrame, figdir: Path) -> list[Path]:
    figdir.mkdir(exist_ok=True)
    doubles = sorted(tidy.loc[tidy["class"] == "double", "strain"].unique())

    written = []
    jobs = [
        (figdir / "growth_curves_singles.svg",
         lambda p: plot_singles(summary, p)),
        (figdir / "growth_curves_singles_replicates.svg",
         lambda p: plot_replicates(tidy, [WT_LABEL] + SINGLES, p,
                                   "WT and single mutants, individual replicate wells")),
        (figdir / "growth_curves_doubles.svg",
         lambda p: plot_doubles(summary, p, log=False)),
        (figdir / "growth_curves_doubles_log2.svg",
         lambda p: plot_doubles(summary, p, log=True)),
        (figdir / "growth_curves_doubles_replicates.svg",
         lambda p: plot_doubles_replicates(tidy, p)),
        (figdir / "growth_curves_doubles_only.svg",
         lambda p: plot_replicates(tidy, doubles, p,
                                   "Double mutants, individual replicate wells", ncol=3)),
    ]
    for path, fn in jobs:
        fn(path)
        written.append(path)
    return written


# --------------------------------------------------------------------------
# QC report
# --------------------------------------------------------------------------


def write_qc_report(path: Path, facts: dict, summary: pd.DataFrame,
                    tidy: pd.DataFrame) -> None:
    """Record every derived number this run depended on, so the figures can be
    checked without re-reading the code."""
    end_t = summary["time_h"].max()
    endpoint = (
        tidy[np.isclose(tidy["time_h"], end_t)]
        .groupby("strain")["od"]
        .agg(mean="mean", sd="std", n="size")
        .sort_values("mean", ascending=False)
    )

    lines = [
        "growth_curves.py QC report",
        "=" * 60,
        "",
        "INPUTS",
        f"  workbook            {facts['xlsx']}  (sheet {facts['sheet']})",
        f"  plate key           {facts['key']}",
        "",
        "TIME AXIS",
        f"  cycles in export    {facts['n_cycles']}",
        f"  read interval       {facts['interval_s']:.1f} s  ({facts['interval_s'] / 60:.2f} min)",
        f"  backward jumps      {facts['n_breaks']}  (repaired by reconstruction)",
        f"  full run length     {facts['full_run_h']:.2f} h",
        f"  truncated to        {facts['n_kept']} cycles, {facts['kept_h']:.2f} h",
        "",
        "BLANK CORRECTION",
        f"  blank wells         {facts['n_blank_wells']}",
        f"  blank mean at t0    {facts['blank_mean_t0']:.4f}",
        f"  blank mean at end   {facts['blank_mean_end']:.4f}",
        f"  drift over run      {facts['blank_drift']:+.4f}",
        f"  SD across blanks    {facts['blank_sd_across_wells_end']:.4f}  (at end)",
        "",
        "WELLS",
    ]
    for cls, n in facts["class_counts"].items():
        lines.append(f"  {cls:<18}{n}")
    lines += [
        "",
        f"ENDPOINT OD600 at {end_t:.2f} h (blank-subtracted)",
        "",
    ]
    lines += ["  " + l for l in endpoint.round(3).to_string().splitlines()]

    high_cv = endpoint[(endpoint["sd"] / endpoint["mean"]).abs() > 0.15]
    lines += ["", "REPLICATE SPREAD"]
    if high_cv.empty:
        lines.append("  no strain exceeds 15% CV at the endpoint")
    else:
        lines.append("  strains above 15% CV at the endpoint -- inspect the")
        lines.append("  replicate figures before trusting their means:")
        for strain, row in high_cv.iterrows():
            lines.append(f"    {strain:<14}CV {100 * row['sd'] / row['mean']:.0f}%")

    path.write_text("\n".join(lines) + "\n")


# --------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------


def main() -> int:
    for required in (XLSX, KEY):
        if not required.exists():
            raise SystemExit(f"missing input: {required}")

    check_font()

    print(f"reading {XLSX.name} [{SHEET}]")
    times_raw, od = load_plate(XLSX, SHEET)

    time_h, interval_s, n_breaks = reconstruct_time(times_raw)
    print(f"  {len(time_h)} cycles at {interval_s:.1f} s "
          f"({interval_s / 60:.2f} min), {time_h[-1]:.2f} h total")
    if n_breaks:
        print(f"  repaired {n_breaks} backward jump(s) in the export's time row")

    # Blank subtraction and the processed tables run over the WHOLE time
    # course; TRUNCATE_H is a plotting choice applied further down. Keeping
    # the processed data complete means downstream analyses (curve fitting,
    # for instance) can pick their own window without re-parsing the Tecan
    # export and re-deriving the blank correction.
    strains = load_strain_key(KEY)
    classes = strains.map(classify)
    class_counts = classes.value_counts().to_dict()
    print(f"  wells: " + ", ".join(f"{k} {v}" for k, v in class_counts.items()))

    blank_wells = strains.index[strains == BLANK_LABEL].tolist()
    od_bs, blank_stats = subtract_blanks(od, blank_wells)
    print(f"  blank-subtracted using {blank_stats['n_blank_wells']} wells "
          f"(drift {blank_stats['blank_drift']:+.4f} over the run)")

    tidy = build_tidy(od_bs, od, time_h, strains)
    summary = summarise(tidy)

    processed = REPO / "run" / "processed"
    processed.mkdir(exist_ok=True)
    blank_mean = od.loc[blank_wells].mean(axis=0)
    pd.DataFrame({"time_h": time_h, "blank_mean_od": blank_mean.to_numpy()}).to_csv(
        processed / "blank_mean.csv", index=False)
    tidy.to_csv(processed / "od_blank_subtracted.csv", index=False)
    summary.to_csv(processed / "strain_summary.csv", index=False)
    print(f"  wrote {processed.name}/od_blank_subtracted.csv "
          f"({len(tidy):,} rows, full {time_h[-1]:.2f} h) and strain_summary.csv")

    # Everything from here on is the plotting window.
    plot_tidy = tidy[tidy["time_h"] <= TRUNCATE_H].copy()
    plot_summary = summary[summary["time_h"] <= TRUNCATE_H].copy()
    print(f"  figures truncated to {plot_tidy['time_h'].nunique()} cycles, "
          f"{plot_tidy['time_h'].max():.2f} h")

    facts = {
        "xlsx": XLSX.name, "sheet": SHEET, "key": KEY.name,
        "n_cycles": len(times_raw), "interval_s": interval_s, "n_breaks": n_breaks,
        "full_run_h": float(time_h[-1]),
        "n_kept": int(plot_tidy["time_h"].nunique()),
        "kept_h": float(plot_tidy["time_h"].max()),
        "class_counts": class_counts, **blank_stats,
    }
    write_qc_report(REPO / "run" / "qc_report.txt", facts, plot_summary, plot_tidy)
    print("  wrote qc_report.txt")

    for path in build_figures(plot_tidy, plot_summary, REPO / "run" / "figures"):
        print(f"  wrote figures/{path.name}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
