# growthcurve_claude

DRAFT -- bullet points to be rewritten before the repo goes public.

- Growth curves for the synthetic-lethal double-mutant plate (Tecan infinite 200Pro, OD600, 30 C, ~74 h).
- Produces `growth_curves_doubles.svg`: a grid with one panel per double mutant, each showing WT, the two single mutants and the double, as mean +/- SD of 5 replicate wells, plotted to 36 h.
- No curve fitting or smoothing. Each curve is measured OD600 minus the per-timepoint mean of 16 blank wells.

## Layout

- `scripts/growth_curves.py` -- the analysis and figures
- `scripts/tecan.py` -- reads the Tecan export, rebuilds the time axis, subtracts blanks
- `data/synthetic_lethal_tecan_8-29-26.xlsx` -- raw Tecan i-control export, unmodified
- `data/strain_key.csv` -- plate map (rows a-h x columns 1-12 -> strain)
- `environment/requirements.txt` -- pinned package versions
- `expected/` -- reference output from the published run, for checking a clone
- `run/` -- outputs are written here (not tracked)

## Reproduce

```
pip install -r environment/requirements.txt
python scripts/growth_curves.py
```

- The script writes six figures to `run/figures/`. The one in the paper is `growth_curves_doubles.svg`.
- It also writes the processed tables to `run/processed/` and a QC report to `run/qc_report.txt`.
- Check a run: `run/qc_report.txt` should be identical to `expected/qc_report.txt`. The SVG will differ from `expected/` only in the random element IDs and timestamp matplotlib writes into every file.
- Text is written as live Arial (`svg.fonttype: none`). It renders identically only where Arial is installed.

## Provenance notes

- Run date: the filename says 8-29-26, but the export records a start of 2026-08-25 4:56 PM. The run lasted ~74 h and the file was last saved 2026-08-30. The original filename is kept.
- The export's `Time [s]` row has one backward jump. `tecan.reconstruct_time()` rebuilds the axis from the read interval (889.8 s); see its docstring.
- The export header contains the instrument serial, the acquisition PC name and the Windows user name. The file is shipped unmodified.
- `tecan.py`'s docstring mentions `dose_response.py` (an FK506 analysis that shares the reader). That script is not in this repo yet.
- 2026-10-29: the only code change from the run that produced the figure is moving the input/output paths into `data/` and `run/` (see the second commit). Results are byte-identical.

## TODO

- LICENSE, CITATION.cff, Zenodo DOI for the publication release
- Add the FK506 dose-response analysis (`dose_response.py`) and growthcurver comparison (`orthodox_growthcurver.R`)
