# Shared load-state certificates on independently characterized antennas

Start with **Array_State_Count_Proof.pdf** for the result and **REPORT.md** for the derivations, individual port assignments, input conventions and rounding margin. Neither CST nor a commercial software license is required to verify these claims.

## Run the checks

Use Python 3.10 or later. From this directory on Windows the complete test takes two commands:

```
py -m pip install numpy scipy mpmath
py run_all.py
```

On macOS/Linux replace `py` with `python3`. Do not run with `-O`, which would disable assertions. The two five-element decisions run in seconds. The ten-load covers are slower. No optimization, internet access or random seed is needed. The exact algebra and covers use only NumPy; reprocessing and source interval checks also use SciPy and mpmath. Tested with Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0. Logs of the successful runs are included. A different BLAS may change final displayed digits in the floating-point diagnostics, not the integer check on the supplied matrices.

| File | What it verifies |
|---|---|
| `verify_55.py` | Five-element 55-port array: one row rules out one shared state; four rows rule out two shared states for a second sector pair. Actual witnesses use all five loads. Also verifies the individual state minima and repeats on a second angular grid. |
| `verify_port_bound.py` | Ten-load 11-port device: nine-row upper bounds exclude two shared states. Also tests the single-row relaxation separately. |
| `verify_certificate.py all` | All ten rows: independent continuous binary-exclusion cover, uniform-load exclusions and three-state witnesses, including two normalization/grid checks. |
| `self_check.py` | Exact evaluation of the projective Bernstein construction and an independent identity check on the two-dimensional Rayleigh restriction. |
| `verify_55_source.py` | Bridges both primary integer certificates back to the decimal network and field exports. Includes `verify_source.py` for the 11-port input. |
| `build55.py`, `build_inputs.py` | Optional: rebuild `array55_model.json` and `reduced_model.json` from source data and reproduce witness powers via scattering waves. Run from an extracted, writable directory. |
| `check_upstream55.py PATH` | Optional: authenticate every 55-port excerpt against the original repository. PATH is the local root of a checkout at the commit below. |

## Data provenance

A. Salmi, M. Čapek, L. Jelínek, A. Lehtovuori and V. Viikari, “Optimization of Embedded Element Patterns of Reactively Loaded Antenna Arrays,” *IEEE Transactions on Antennas and Propagation* 73(10), 7655–7669 (2025). [Paper](https://doi.org/10.1109/TAP.2025.3579156) · [Zenodo record](https://doi.org/10.5281/zenodo.14412065) · [pinned public repository](https://github.com/asalm1/optimization-of-embedded-element-patterns-of-reactively-loaded-antenna-arrays/tree/d7688299930dfdc96039058296db4d16bc413f60).

The authors generated the underlying CST network and patterns, not the new state-count examples. Source directories in the repository are `simulation_data/all_ports_active/singledriven` and `simulation_data/all_ports_active/multidriven`. Network and pattern data are redistributed under the repository's [CC BY 4.0 license](https://creativecommons.org/licenses/by/4.0/); full upstream license in `DATA_LICENSE.txt`.

- `source11/` contains the original Touchstone file and 11 complex polarimetric embedded patterns. The Git blob IDs are in `source_blob_manifest.json`.
- `array55/` contains the exact 5 GHz network block and two angular strips sampled at 1° from the native 0.5° patterns. The ten source ports are 1–5 and 51–55. Pattern columns are azimuth, polar angle, real/imaginary Eθ, real/imaginary Eφ. The source manifest records all underlying Git object IDs, native headers and the pinned revision. Excerpts omit unrelated frequencies, directions and excitation files; numeric field strings are retained. Local whitespace may differ from the original. Only available angle samples are used. The five active feeds are combined into one equal-phase beam mode; all other external feed modes are matched.
- The resistance, sector masks, thresholds, switch assignments, reduced matrices, certificates and reports are new. They are not measurements, source authors' design recommendations, or a claim of optimum array efficiency.
