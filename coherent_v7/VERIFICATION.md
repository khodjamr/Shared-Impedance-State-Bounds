# Release verification

The numerical reference set was regenerated from the distributed Python sources into a new directory, with one BLAS thread and Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0. The 16 resulting CSVs and 25 compressed certificate files matched the reference set byte for byte on this host. The separate programs for data consistency and certificate replay both passed.

| Test | Result and scope |
|---|---|
| Four-port small cases | 29 thresholds: 4 exact zeros by construction; 25 positive-gap intervals each of width 0.00003. |
| Certified endpoint example | Centred circle, gap 0.60: 0.13224 excluded; 0.13227 sufficient; lower sector fractions 0.2956835 and 0.2956835. |
| Independent replay of negative claims | All 25 full-square covers verified by a different subdivision implementation using unbounded Python integers. Total: 54,071 boxes. |
| Independent forward checks for small cases | Over 58 mode evaluations: full-angle field-error difference at most 1.7e-16; source-work power residual at most 3.4e-16; sampled Gram power discrepancy at most 4.5e-16. These are floating-point cross-checks, not the widths of the rigorous field brackets. |
| Larger-case powers | Independent 160-point Gauss integration fell inside the interval sector-power enclosures for both modes in all five binary examples. |
| Alphabet-size comparison | On the 64-port ellipse, all 512 rows of rational load assignments and upper row radii were independently regrouped to reproduce both separate and shared state-count intervals at K = 2, 4, 8, 16. |
| Unplanted targets | Both normalized out-of-radiation-space residuals have strictly positive lower endpoints. Both original individual words meet the 3% perturbation threshold and their power floors. |
| Figures | Three vector PDFs created by the distributed Wolfram package. A separate execution parsed the .nb file and returned three native Graphics expressions from Figure7[i]. All rendered panels, data axes and legends were visually inspected. Release test used Mathics3; native Mathematica 9 was not available. |
| Paper | Eight pages including references, three figures, four CSV-derived tables, no unresolved citations or references or overfull boxes in the final LaTeX log. Drawing fonts are embedded in the distributed manuscript PDF. |

The row bound is one-sided, the derivative formula is local, and neither is a proof for a different physical aperture. An independent implementation of the integer replay is not an independent validation of the finite-port physical model.
