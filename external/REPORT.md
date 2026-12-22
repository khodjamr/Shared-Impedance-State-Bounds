# How many load states do the published antennas need?

**Result.** For a five-element, 55-port full-wave array with one switch per element, the minimum shared state count is two for one pair of transmit sectors and three for another. A single port row settles the first comparison. Four of the five switch-port rows settle the second, even if the omitted port current is left free. A separate 11-port antenna with ten switchable loads also needs three states for a specified pair of transmit sectors.

The CST port matrices and complex embedded patterns are independent data from A. Salmi, M. Čapek, L. Jelínek, A. Lehtovuori and V. Viikari, “Optimization of Embedded Element Patterns of Reactively Loaded Antenna Arrays,” IEEE Transactions on Antennas and Propagation, 73(10), 7655–7669 (2025), [paper](https://doi.org/10.1109/TAP.2025.3579156), [data](https://doi.org/10.5281/zenodo.14412065). The feed configuration, switch model, sector specifications and certificates below are new benchmark calculations, not results claimed by those authors. The sectors were selected after exploratory calculations; the exclusions are global, not statistical.

## 1. Physical problem

At 5 GHz let every switch choose a load 5 + jx ohms, with **any finite real** reactance x. The resistance is held fixed; the count is not a lower bound over arbitrary complex impedances. A mode may change every assignment, but all modes must use the same set of available loads. K counts distinct loads in the shared set, not switches or bits. Power h is the power in a specified solid-angle sector divided by the net power accepted at the driven feed, including dissipation. The table gives percentages, not fractions of radiated power or peak gains.

For Salmi et al.’s five-element array, combine CST feed ports 1 to 5 into the normalized equal-amplitude, in-phase incident-wave mode. The four orthogonal feed modes are matched. The five tunable loads are on CST ports 51 to 55, one per element; the other 45 scatterer ports are matched to 50 ohms. No periodic equality is imposed on the five loads, and all five original radiators take part. For the separate single-driven connected bowtie-slot radiator, feed port 1 and tune all ten ports 2 through 11. The 55-port array is not assumed to have 55 independently switched loads.

| Device and sector | Polar angle θ | Azimuth φ | Specified h | Achieved h |
|---|---:|---:|---:|---:|
| Five elements, A | 112°–140° | 156°–180° | 1.080% | 1.13158% |
| Five elements, B | 8°–48° | 0°–24° | 0.320% | 0.33973% |
| Five elements, C | 104°–120° | 0°–24° | 0.164% | 0.16696% |
| Five elements, D | 48°–64° | 156°–180° | 0.066% | 0.06747% |
| Ten loads, E | 40°–80° | 150°–210° | 7.800% | 8.00983% |
| Ten loads, F | 40°–80° | 240°–300° | 3.400% | 3.47318% |

The C and D objectives concern windows of 16° by 24°, not a broad hemispherical beam. The reported small percentages are not total radiation efficiencies. The letters E,F denote the two modes called A,B inside the 11-port verifier. There is no scattering or receiving specification in this benchmark.

The constructive port assignments, in increasing CST port order, are:

| Mode | Reactances of the tunable loads (ohms) |
|---|---|
| A | 250, 250, 250, 250, 250 |
| B | −20, −20, −20, −20, −20 |
| C | 250, −100, 250, 250, −100 |
| D | −20, −20, −100, −100, −100 |
| E | 30, 30, 70, 30, 70, 30, 30, 70, 30, 30 |
| F | −100, −100, 30, 30, 30, 30, 30, 30, −100, −100 |

## 2. Port matrices and power normalization

The two native far-field components Eθ and Eφ refer to the same coordinate origin for all ports of each model. Let S be the network matrix in its 50-ohm reference basis; let F collect matched-port embedded patterns for each polarization. For the five-element system use the ten published excitation columns (1–5, 51–55). The real isometry U maps the first reduced incident wave to the physical five-feed vector (1,1,1,1,1)/√5 and passes the last five waves unchanged. The reduced data are Sᵣ = Uᵀ S₁₀ U and Fᵣ = F₁₀ U. The matched omitted ports require no additional Schur complement in the incident-wave basis. For the 11-port model no modal reduction is needed.

With incident vector a and outgoing vector b = Sᵣa, normalize a₀ = 1. Then h = (aᴴGₘa)/(1 − |b₀|²). Gₘ is the weighted sum of EθᴴEθ + EφᴴEφ over the sector divided by 377 ohms, the impedance convention used by the source authors. The common factors of 1/2 cancel (CST stimulated power 0.5 W). Positive composite Simpson weights include sin θ; the five-element result uses 1° samples of the native 0.5° data, the 11-port result native 2° samples. Thus the certified observable is a specified sector integral evaluated from the tabulated patterns, not a claim about unobserved continuous-angle behavior.

In port currents u, put T = √50 (I − Sᵣ)⁻¹, Z = 50(I + Sᵣ)(I − Sᵣ)⁻¹, Bₘ = TᴴGₘT and D = Herm(Z) + diag(0,5,…,5). Then

    hₘ(u) = (uᴴBₘu)/(uᴴDu).

A switch at i with reactance x imposes the row aᵢ(x)u = 0, where aᵢ(x) = Zᵢ: + (5 + jx)eᵢᵀ. For any matrix C of enforced rows, the original sector-power bound is γₘ(C) = max{hₘ(u) : Cu = 0, u ≠ 0}. Every physically feasible current belongs to this kernel. Therefore hₘ ≤ γₘ(C), regardless of the omitted loads. In current coordinates the accepted source power includes radiation, intrinsic device loss, matched-port extraction and switch dissipation, where applicable.

## 3. The proofs of necessity

**One common state fails for A/B.** Put L = Bₘ − tD and a = a₅₅(x). At the working thresholds L has one positive eigenvalue. The one-row Rayleigh bound can reach t only when q(x) = aL⁻¹aᴴ ≤ 0. This follows by decomposing the current space into ker a and its L-orthogonal complement spanned by L⁻¹aᴴ. If q > 0 the positive direction has been removed. The polynomial q is a real quadratic. The exact determinant test at floors just below the required ones gives:

- A: q is concave and positive at both −150 and 80 ohms. It is positive throughout that interval; port 55 must therefore lie outside it.
- B: q is convex, is positive at both endpoints, and its derivative is negative at −150 and positive at 80. Hence q is positive outside the same interval; port 55 must lie strictly inside it.

One shared state cannot meet both requirements. The two uniform words in the table attain both floors. Consequently K_A = K_B = 1 and K_shared = 2.

**Two common states fail for C/D and E/F.** For a proposed binary alphabet {x,y}, the modes may pick independent words. Retain four of five loaded rows in C and D, omitting CST port 55 or 52, respectively. Retain nine of ten rows in E and F, omitting port 11 or 7, respectively. No omitted port is fixed in the exclusion: its current is free. These relaxations leave a two-dimensional current space with basis V. Let L = Bₘ − tD. As L has only one positive eigenvalue, VᴴLV cannot have two. Thus

    det(VᴴLV) > 0  implies  VᴴLV is negative definite,  so  γₘ(C) < t.

Use maximal minors w of the retained port matrix as homogeneous coordinates of its kernel plane. For a positive, nonzero normalization factor, det(VᴴLV) equals wᴴ(∧²L)w times that factor, by Cauchy–Binet. Here the (ij,kl) entry of ∧²L is Lᵢₖ Lⱼₗ − Lᵢₗ Lⱼₖ. Every maximal minor is separately affine in each row load. When a word assigns x to a rows and y to b rows, the exclusion polynomial −wᴴ(∧²L)w has bidegree at most (2a,2b). Its Bernstein coefficients therefore give upper bounds on entire rectangles in load space.

Three closed projective intervals cover the real line: the negative tail, [−100,100] ohms, and the positive tail. For the tails the endpoints at infinity are represented homogeneously; the denominator is not discarded. Exchange of the names x and y leaves six chart pairs to check. Each chart is split until every word in at least one mode has a strictly negative polynomial upper bound. This tests all 2⁴ retained words per mode on the five-element array, and all 2⁹ on the ten-load radiator, without forcing the two modes to use the same word. The cover has 26 final boxes for C/D (16 excluding C, 10 excluding D), and 100 for E/F (93 excluding E, 7 excluding F). For each of C, D, E and F an additional all-equal-load univariate test excludes every one-state assignment. The separate counts are therefore exactly two, and the witnesses prove that the shared counts are exactly three.

The one-row test by itself does not prove the three-state result for E/F: all real reactances pass all twenty individual one-row necessary tests at the nominal floors in the archived rational matrices. An independent calculation retaining all ten equations excludes two states on 117 boxes at lower floors, 7.4% and 3.2%. Together with the witnesses and transfer margin, this establishes three states throughout [7.41%,8.00%] × [3.21%,3.47%]. For the five-element C/D result a conservative certified rectangle is [0.1636%,0.1668%] × [0.0656%,0.0674%]. Thus neither three-state decision rests on a single pair of thresholds.

## 4. Why the computation is a proof

The reduction stores the entries of Z and each Bₘ on a 10⁻⁸-ohm lattice. Exact Gaussian-integer fraction-free elimination supplies the polynomial numerator values at the corners. Grouping vertices by the number of high loads in each label group gives tensor Bernstein coefficients by determinant multilinearity. The sign test uses integer arithmetic; the only truncations are upward roundings for polynomial upper bounds (including every de Casteljau midpoint). A leaf is discarded only when every surviving word has a strictly negative upper bound. If a cover cannot prove its result, the verifier fails. Direct evaluation of the determinant identity and checks on all nine directed chart combinations are in self_check.py.

An independent validation reconstructs the primary matrices from decimal Touchstone values and both decimal pattern components. Field products are exact rational numbers; trigonometric factors and basis changes use interval arithmetic, and the inverse is independently enclosed by a Neumann residual. Every real and imaginary matrix component agrees with the archived integer snapshot to less than 10⁻⁸ ohms. The 12 complete input files for the 11-port radiator match the upstream Git blobs. For the 55-port array the exact excerpts, complete source blob identifiers and a comparison utility are supplied.

**Transfer to the source decimals.** Let ε bound the spectral discrepancy of Z, D or Bₘ. Component enclosures give ε ≤ 10⁻⁷ for the six-dimensional reduced array and ε ≤ 2×10⁻⁷ for the 11-port system. Both D and its snapshot exceed I in the numerical ohm convention. On a retained set of rows, hold all free components fixed. Subtracting the two loaded linear systems gives ||û−u|| ≤ ε||u||/5, since the retained loaded principal block has Hermitian part greater than 5I. This works for a free physical current, a single row, several rows and a fully loaded witness. At fixed u the Rayleigh quotient changes by at most 2ε since 0 ≤ B̂ₘ ≤ D̂. The change of direction in the D̂ metric contributes at most √tr(D̂) ε/5: the sine of the angle of two normalized vectors bounds the difference of their Rayleigh quotients for 0 ≤ D̂⁻¹ᐟ²B̂ₘD̂⁻¹ᐟ² ≤ I. The resulting total absolute errors are less than 6×10⁻⁷ or 1.1×10⁻⁶ of accepted power, respectively. Working exclusion floors lie below the stated requirements by more than these margins; witness powers lie above them by more than the margins.

**Data checks.** A direct terminated scattering-wave solve recovers every witness independently of the impedance-matrix proof. The 55-port count is unchanged using 2° sector quadrature instead of 1°. For the 11-port radiator the sampled full-sphere powers are 1.06% to 11.73% below the corresponding embedded-pattern header values, depending on port. This is not silently corrected. The primary result uses the native fields; both 4° integration and rescaling each embedded amplitude to match its own header give the same state count at 7.8%/3.4%. These are sensitivity checks, not measurement or a bound on CST model error.
