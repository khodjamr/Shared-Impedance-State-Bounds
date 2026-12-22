# Shared impedance states in reconfigurable transmitting antennas | version 11

Companion to **How Many Impedance States Must a Reconfigurable Antenna Share Across Radiation Modes?** by Mohamed R. Khodja and Ghala A. Alomar.

A state is a load impedance. A word specifies which state each port uses in a particular mode. Each two-mode task has its own shared alphabet. This repository includes all input data required for the offline numerical proof, the output tables and the two Mathematica figures.

## 1. Verify the results on Windows

Extract the entire archive. In Command Prompt, open the directory containing `verify_v11.py`. Use the same Python installation for the following commands:

```bat
py -3.12 -m pip install -r requirements.txt
py -3.12 verify_v11.py --full --regenerate-v7
```

On Linux or macOS substitute `python` for `py -3.12`. Tested with Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0. Leave assertions enabled. No network access is needed after installing the dependencies. No commercial field solver or Mathematica installation is required for these calculations.

- **New results only:** `py -3.12 verify_v11.py --new-only --full` rebuilds every new cover, bound, direct wave check and tolerance test.
- **Quick check:** `py -3.12 verify_v11.py --new-only` checks the source transfer, continuous bounds, words, one-state covers, stability and rounding but assumes the saved two-state exclusions. It does not prove the two-state lower bound by itself.
- **Whole article:** the command above without `--new-only` and with `--full --regenerate-v7` also runs the earlier port, coherent-field and analytic examples. Allow several minutes. The expected final line is `PASS: version 11, all new exclusion covers and 5 byte-identical regenerated CSV files.` See `logs/full_v11.log`.
- Output comparisons use a temporary folder. To keep a second copy of the five new tables use the following two commands with a new directory name:

```bat
py -3.12 loss11.py my_v11_results --full
py -3.12 uniform11.py my_v11_results/uniform.csv
```

An unresolved interval raises an exception. It is never counted as evidence against a design. Do not run with `-O`. The top-level SHA-256 manifest is for the untouched archive. It will change after editing, plotting with a different backend or saving notebook outputs.

## 2. Display and export the two figures without solving anything

1. Keep `figures/`, `reference10/` and `reference11/` in the same parent directory. Open `figures/RunFigures11.nb` in Mathematica. Use a fresh kernel and evaluate the five cells in order.
2. The first loads `StateCountFigures11.m`; `Figure11SelfTest[]` should return `True`. The next two cells display `Figure11[]` and `LossFigure11[]`. The final command `ExportFigures11[]` writes the two vector PDFs in `figures/output/`. To keep the originals, use `ExportFigures11["C:/Research/plots"]` instead.
3. Figure 1 reads `reference10/fig1_certified_boxes.csv`. Each of the 26 rows is a whole certified box, not an interpolated grid point. The three chart coordinates represent the two tails and central interval. Figure 2 reads `reference11/fig2_loss_bounds.csv`. The bars are bounds on the best binary design; the squares are upper bounds on the loss of specified triples. They are not confidence intervals.
4. Edit `scene[]` or `lossScene[]` for formatting and reload the package. Both notebook plots and the portable vector writer in `VectorBackend.m` use the same drawing primitives. Only CSV files are needed to plot. Version 11 uses Mathematica 9-compatible syntax. Package evaluation, the self-test, two Graphics objects and both PDF exports were checked in Mathics3 10.0.1. The notebook was independently tested in Mathematica 9.0 for Windows (64-bit). The self-test passed, both figures were displayed successfully, and the exported PDF files were byte-for-byte identical to those distributed with the manuscript.

## 3. Read the results

At 5 GHz the 11-port model drives port 1 and loads ports 2 through 11 in that order, at fixed resistance 5 ohms. E and F are integrated sector powers; G and H are total two-polarization intensities at theta 0 and 20 degrees, phi 0, in inverse steradians per unit reference power. The directions are those of Study 1 of Salmi et al. The load model and the performance tests are ours. Accepted power is net power entering the feed. Incident power includes the cost of mismatch at 50 ohms.

| Mode pair | Reference | Best one state (dB) | Best pair (dB) | Specified triple, at most (dB) |
|---|---|---:|---:|---:|
| E/F | Accepted | 4.64 to 4.65 | 1.57 to 1.66 | 0.86 |
| E/F | Incident | 6.88 to 6.91 | 1.73 to 1.87 | 0.88 |
| G/H | Accepted | 3.97 to 4.03 | 1.08 to 1.18 | 0.79 |
| G/H | Incident | 6.69 to 6.77 | 1.12 to 1.24 | 0.79 |

Loss is the worst of the two mode losses relative to each mode's own continuously tuned optimum under the same power reference. One shared triple per task works for both power references. These are not four modes served by one switch.

| Manuscript item | Calculation and data |
|---|---|
| Tables 1 and 2 | `reference10/external_witnesses.csv`: six sectors and exact rational powers. `external/verify_55.py` covers A/B and C/D. `external/verify_port_bound.py` and `verify_certificate.py` cover E/F. In the legacy 11-port scripts only, E/F are named A/B. |
| Fig. 1 and the performance-margin comparison | `make_release_data.py` and `check_decision_scores.py`. Full interval, volume and nonoverlap checks, and worst-mode margins. |
| Tables 3 and 4, Fig. 2 | `inputs11/dual_witnesses.json` contains the prescribed continuous tuning, multiplier numerators on a 1e8 scale and snapshot ceilings. `loss11.py` contains the load words, cuts and proof. `reference11/power_enclosures.csv` gives outward enclosures and multipliers. `fig2_loss_bounds.csv` is the plotting table. |
| One-state reference, Table 5 | `uniform11.py` and `reference11/uniform.csv`: trial reactance, two cuts, leaf counts and dB interval. |
| Two-state exclusions | `reference11/covers.csv` counts all-row binary leaves. The individual_first_exclusions column is zero if no individual test was requested for that row. The last row is the additional E-only incident-power test. |
| Feed mismatch | `reference11/wave_checks.csv`: independent wave-coordinate scores and mismatch. The suffix following continuous or binary identifies the design reference. Both power scores are reported for every supplied design. |
| Stability | `loss11.py`: detune, source_bridge and bounds. A 0.40-ohm perturbation applies to fixed words versus the nominal reference; 0.01 ohm plus a relative power-form variation of 0.5 percent allows the reference to change. Neither guarantees arbitrary independent errors in complex pattern entries. |
| Analytic examples and Table 6 | `examples/` and `coherent_v7/reference/state_counts_64.csv`. The coherent-field problem has its own objective, original scripts and archived data. The 64-load results are not 1-dB power tests. |

## 4. Research and provenance

`candidates11.py` is optional. Run it with `--continuous`, `--task EF` or `--task GH` to explore floating-point multiplier searches and candidate designs. It enumerates assignments on trial levels before local refinement. The trial levels and search bounds do not constrain the proved exclusion domain, which includes every finite real reactance. This script illustrates the search and is not a replay of every exploratory run. The proof uses the explicit witnesses, not the optimizer termination status. A different solution from the optional search changes none of the published files.

The numerical source checks are offline. For an optional online check of the archived 55-port extracts, `python check_public_source.py` downloads about 235 MB to a temporary directory and checks the pinned Git revision. To rebuild older source reductions, use a separate copy of `external/` and follow its instructions. The older logs and reports describe the original studies; `verify_v11.py` and `logs/full_v11.log` cover this release.


Original full-wave data: **Albert Salmi, Miloslav Čapek, Lukáš Jelínek, Anu Lehtovuori and Ville Viikari**, [TAP paper](https://doi.org/10.1109/TAP.2025.3579156), [data archive](https://doi.org/10.5281/zenodo.14412065). The pinned revision and per-file hashes are under `external/`. Source extracts and reductions retain attribution and the CC BY 4.0 notice in `external/DATA_LICENSE.txt`. The drive, sector specifications, certificates and particular load assignments are new analyses, not results reported by the source authors. The three-dipole example is a published analytic model, not measured data.
