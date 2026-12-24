# The model

This page states the equations OLIVIA implements and names the function that implements each one. It is the
reference for anyone changing the likelihood. Notation: $t$ is time (JD), $P$ period, $K$ RV semi-amplitude,
$e$ eccentricity, $\omega$ argument of periastron, $i$ inclination, $\Omega$ longitude of the ascending node, $\lambda$
mean longitude, $M_\star$ host mass, $m$ companion mass, $\varpi$ parallax.

The posterior of one fit is

$$\ln p(\boldsymbol\theta\mid D) = \ln \pi(\boldsymbol\theta) + \ln \mathcal L_\mathrm{ast}(\boldsymbol\theta)
 + \ln \mathcal L_\mathrm{RV}(\boldsymbol\theta)\;[+\ \text{HGCA terms}] + \text{const},$$

evaluated by `JointModel.log_prior` + `JointModel.log_like` (`model.py`) and, identically but vectorized over many
$\boldsymbol\theta$ at once, by `BatchEvaluator` (`batch.py`).

---

## 1. Orbits (orvara conventions): `orbit.py`

Each companion is described internally by orvara's seven parameters

$$(m,\ a,\ \sqrt e\sin\omega,\ \sqrt e\cos\omega,\ i,\ \Omega,\ \lambda_{2010}),$$

with $m$ in M_sun, $a$ (`sau`) the relative semi-major axis in AU, angles in radians and $\lambda_{2010}$ the mean
longitude at 2010.0 (JD 2455197.5, `constants.JD_ORVARA_REF`). $\omega$ is the argument of periastron of the
**companion**; the star moves on the mirrored orbit.

* Mean anomaly: $M(t) = 2\pi (t - t_{2010})/P + \lambda_{2010} - \omega$; Kepler's equation $M = E - e\sin E$ is
  solved by `kepler.solve_kepler` (vectorized Newton iterations).
* Period from Kepler's third law with $P^2 = a^3/M_\mathrm{tot}$ (yr, AU, M_sun; 1 yr = 365.25 d).
* **Multiple companions** (orvara Sect. 3.4): companion $k$ orbits the interior mass
  $M_\mathrm{int,k} = M_\star + \sum_{j: a_j<a_k} m_j$; its reflex fraction is $m_k/(M_\mathrm{int,k}+m_k)$; the
  contributions are summed (no mutual interactions in the Keplerian model).
* Star RV: $v(t) = +K[\cos(\nu+\omega) + e\cos\omega]$ with
  $K = \frac{2\pi a \sin i}{P\sqrt{1-e^2}}\,\frac{m}{M_\mathrm{tot}}$ (in m/s).
* Star sky offset (east, north) in AU:
  $(\Delta\alpha^*, \Delta\delta) = -\frac{m}{M_\mathrm{tot}}\,a\,(BX + GY,\ AX + FY)$ with the Thiele–Innes
  constants $A,B,F,G$ of Brandt et al. (2021, Eqs. 7–10) and $X=\cos E - e$, $Y=\sqrt{1-e^2}\sin E$.

`PlanetSet` computes all derived per-companion quantities for one parameter vector; `PlanetSet.offsets_rv` gives
the offsets and RV of one companion at a set of epochs. `tests/test_orvara_crosscheck.py` checks these against
orvara 1.1.4 (agreement to 10⁻¹² m/s and 10⁻¹⁵ AU).

## 2. Sampled parameters: `JointModel._build_params`, `JointModel.orvara`

orvara samples $(m, a, \lambda_{2010})$. For a well-measured short period this is a razor-thin ridge in
$(M_\star, a, m)$ and $\lambda_{2010}$ is almost perfectly correlated with $P$, which made multi-companion runs fail.
OLIVIA therefore samples the "observable" parameters

| block | parameters | prior (before the Jacobian) |
|---|---|---|
| star | `mpri` | Gaussian `star.mpri`, or log-flat if no σ |
| each astrometric companion $k$ | `P<k>` [d], `K<k>` [m/s], `esino<k>`, `ecoso<k>`, `inc<k>`, `asc<k>`, `lam<k>` | log-flat, log-flat, uniform, uniform, sin i (or uniform), uniform, uniform |
| each RV-only companion | `P<k>`, `K<k>`, `esino<k>`, `ecoso<k>`, `lam<k>` | as above |
| RV noise | `jit_rv` (or `jit_rv_<inst>`) | log-flat |
| RV trend (optional) | `rv_dvdt` [m/s/yr], `rv_d2vdt2` [m/s/yr²] | uniform |
| astrometric noise (optional) | `jit_gaia`, `jit_hip` | log-flat |

`lam<k>` is the mean longitude at `model.lambda_ref_jd` (default: the median RV epoch), which removes the
$P$–$\lambda$ correlation. Parameter bounds are in `JointModel.lo`/`hi`; `asc` and `lam` are allowed on
$[-\pi, 3\pi]$ so that walkers can cross $0$/$2\pi$ freely.

**Conversion to orvara parameters** (`JointModel.orvara`), companion by companion in period order, with
$M_\mathrm{int}$ growing as companions are added:

1. $e = e_s^2 + e_c^2$, $\omega = \operatorname{atan2}(e_s, e_c)$;
2. $a q = K\sqrt{1-e^2}\,P/(2\pi|\sin i|)$ (AU, with $q = m/(M_\mathrm{int}+m)$); then
   $f = (aq/P_\mathrm{yr}^{2/3})^3 = m^3/(M_\mathrm{int}+m)^2$, solved for $m$ by Newton iterations;
3. $a = [P_\mathrm{yr}^2 (M_\mathrm{int}+m)]^{1/3}$;
4. $\lambda_{2010} = \lambda_\mathrm{ref} - 2\pi(t_\mathrm{ref}-t_{2010})/P$.

RV-only companions have no $(i,\Omega)$: they are evaluated with $i = 90°$ (so $m$ is $m\sin i$), enter the RVs
only, and their $m\sin i$ is counted in the interior mass of outer companions.

<a id="priors"></a>

## 3. Priors: `JointModel.log_prior`

$$\ln\pi = \sum_\text{log-flat} -\ln x\ +\ \sum_\text{sin}\ln\sin i\ -\ \tfrac12\Big(\frac{M_\star-\mu}{\sigma}\Big)^2
 \ -\ \sum_k \ln(1.5 - q_k)\ [-\ \text{period priors}],$$

plus hard limits: all parameters inside their bounds; $e_k <$ `e_max`; **companions ordered by period**
($P_0 < P_1 < \dots$, which prevents label switching); $m_k$ inside `priors.msec_msun`.

**The Jacobian term.** With `priors.mass_prior: orvara` (default) the prior is log-flat in $(a, m)$, exactly as in
orvara, although $(P, K)$ are sampled. For fixed $M_\mathrm{int}$, $\ln P = \tfrac32\ln a - \tfrac12\ln(M_\mathrm{int}+m)$
and $\ln K = \ln m - \tfrac12\ln a - \tfrac12\ln(M_\mathrm{int}+m) + \dots$, so
$|\partial(\ln P,\ln K)/\partial(\ln a,\ln m)| = 1.5 - q$ and
$p(\ln P,\ln K) = p(\ln a,\ln m)/(1.5-q)$. `priors.mass_prior: none` drops the term (log-flat in $P$ and $K$).

## 4. The astrometric model: `astrometry.py`

One set of **five global astrometric parameters** $\mathbf g = (\Delta\alpha^*, \Delta\delta, \varpi, \mu_{\alpha*},
\mu_\delta)$ at the reference epoch $t_\mathrm{ref}$ (J2017.5) describes both Hipparcos and Gaia. $(\Delta\alpha^*,
\Delta\delta)$ are gnomonic offsets [mas] from the comparison point $(\alpha_0, \delta_0)$ of the DR4 epoch file.

**Propagation** (`SkyFrame.path`; Butkevich & Lindegren 2014; rectilinear space motion):

$$\mathbf u(t) = \mathbf r_0\,(1 + \mu_r\,\tau f_T) + (\mathbf p_0\mu_{\alpha*} + \mathbf q_0\mu_\delta)\,\tau f_T,\qquad
\varpi(t) = \varpi/|\mathbf u(t)|,$$

with $\tau = (t - t_\mathrm{ref})/\text{yr}$, $(\mathbf p_0,\mathbf q_0,\mathbf r_0)$ the normal triad at the
reference position, $\mu_r = v_r\varpi/A_v$ the radial proper motion from the systemic RV $v_r$
(`star.radial_velocity_kms`; this produces the **perspective acceleration**) and $f_T$ the light-time factor
(`time_factor`, Schiwy et al. 2026 Eq. A.5; `model.light_time`). The orbit is evaluated at the emission time
$t_\mathrm{ref} + \tau f_T$.

**Abscissae** (`al_exact`). The star's direction is projected on the tangent plane of $(\alpha_0,\delta_0)$
(`project`), giving $(\xi,\eta)$ in mas, and the orbit offsets are added there. Then

* Gaia: $w = \sin\theta\,\xi + \cos\theta\,\eta + f\,\varpi(t)$ ($\theta$ = scan angle, $f$ = AL parallax factor);
* Hipparcos: the direction is rotated from the Gaia to the Hipparcos frame,
  $\mathbf u_H = \mathbf u + \boldsymbol\varepsilon(t)\times\mathbf u$ with
  $\boldsymbol\varepsilon(t) = \boldsymbol\varepsilon_0 + \boldsymbol\omega(t - 1991.25)$ (`FrameRotation`,
  `model.hip.frame_rotation`), projected on the tangent plane of the Hipparcos catalog position, and
  $v = \mathrm{CPSI}\,\xi_H + \mathrm{SPSI}\,\eta_H + \mathrm{PARF}\,\varpi(t)$.

Each mission's abscissae are an `ALSet` (`dx`, `dy` = partial derivatives with respect to $(\xi,\eta)$, `f`, `w`,
`sig`, tangent point, frame).

**Linearization** (`linearize`, `JointModel._setup_astrometry`). The exact model is evaluated at a reference
solution $\mathbf g_\mathrm{ref}$ and linearized:

$$w_\mathrm{model} = m_0 + J\,(\mathbf g - \mathbf g_\mathrm{ref}) + \varpi_\mathrm{ref}\,(c_x\,\Delta\alpha^*_\mathrm{orb} + c_y\,\Delta\delta_\mathrm{orb}),$$

where $J$ ($N\times5$) is computed numerically, $(c_x, c_y)$ are the sensitivities of each abscissa to an orbit
offset, and the orbit offsets (AU) are scaled by the projection parallax $\varpi_\mathrm{ref}$ (`plx_ref`; §7).
`JointModel.relinearize(θ)` moves $\mathbf g_\mathrm{ref}$ to the conditional best fit for $\boldsymbol\theta$ with
the exact model (`fit_exact`, Gauss–Newton); after it the residual non-linearity is ≪ 1 µas
(`linearization_error`, printed after the MAP and by `olivia check`). The chain header stores $\mathbf g_\mathrm{ref}$
(`GREF`), because the sampled likelihood depends on it.

## 5. Astrometric likelihood with analytic marginalization: `JointModel.log_like`

The five astrometric parameters have flat priors and enter linearly, so they are integrated out exactly. With
whitened residuals $\mathbf y = (\mathbf w - m_0 - \text{orbit})/\boldsymbol\sigma$, design matrix
$A = J/\boldsymbol\sigma$, normal matrix $\mathsf N = A^\mathsf T A$ (plus the rows below), $\mathbf b = A^\mathsf T\mathbf y$:

$$\chi^2 = \mathbf y^\mathsf T\mathbf y - \mathbf b^\mathsf T\mathsf N^{-1}\mathbf b,\qquad
\ln\mathcal L_\mathrm{ast} = -\tfrac12\chi^2 - \tfrac12\ln\det\mathsf N - \sum\ln\sigma_j - \tfrac{n}{2}\ln 2\pi + \tfrac52\ln 2\pi.$$

* The **conditional best** parameters $\mathbf g = \mathbf g_\mathrm{ref} + \mathsf N^{-1}\mathbf b$ are stored for
  every sample as blobs (`ast_dra_mas`, ..., `ast_pmdec_masyr`); their posterior spread plus the formal covariance
  $\mathsf N^{-1}$ gives the marginal posterior of, e.g., the parallax (`analysis.parallax_posterior`).
* Extra rows of the linear problem: a **Gaussian parallax prior** adds the pseudo-observation
  $(\varpi_0 - \varpi)/\sigma_\varpi$ (row $(0,0,1/\sigma_\varpi,0,0)$); the **HGCA in likelihood mode** adds its six
  whitened proper-motion components (§9).
* σ per abscissa: formal error × `err_scale`, with a fixed (`jitter_mas`) or sampled (`fit_jitter`) jitter added in
  quadrature. With fixed σ, $\mathsf N$, its Cholesky factor and $\ln\det\mathsf N$ are computed once
  (`_prep_normal`); with a sampled jitter they are recomputed for every $\boldsymbol\theta$ (slower: the vectorized
  path is not available).

**Detection statistic** (`chi2_set_refit`, `analysis.delta_chi2`): $\Delta\chi^2 = \chi^2_\mathrm{5par} -
\chi^2_\mathrm{orbit}$, both computed on the DR4 epochs alone with their five parameters refitted to DR4 alone, so
the statistic is the same whether or not Hipparcos/HGCA are in the fit.

<a id="rv-model"></a>

## 6. RV model and likelihood

Model for RV $j$ of instrument $s$:

$$v_j = v_\mathrm{orb}(t_j) + \dot v\,\tau_j + \tfrac12\ddot v\,\tau_j^2 + v_\mathrm{SA}(t_j) + \gamma_s,$$

with $\tau_j = (t_j - t_\mathrm{trend})/\text{yr}$ and the **secular acceleration**
$v_\mathrm{SA} = \dot v_\mathrm{SA}\tau_j$, $\dot v_\mathrm{SA} = A_v\,\mu^2/\varpi$ (in m/s/yr), applied only to
instruments with `rv_sa_corrected: false` (`_setup_rv`). The offsets $\gamma_s$ (flat priors) are marginalized
analytically: with weights $w_j = 1/(\sigma_j^2 + s_\mathrm{jit}^2)$ and residuals $r_j$ (data − model without
offsets), per instrument $A_s = \sum w_j$, $B_s = \sum w_j r_j$, $C_s = \sum w_j r_j^2$:

$$\chi^2 = \sum_s (C_s - B_s^2/A_s),\qquad
\ln\mathcal L_\mathrm{RV} = -\tfrac12\chi^2 + \tfrac12\sum_j\ln w_j - \tfrac12\sum_s\ln A_s - \tfrac{n}{2}\ln2\pi + \tfrac{n_s}{2}\ln 2\pi.$$

The conditional offsets $B_s/A_s$ are stored as blobs (`rv_offset_<inst>`; convention: data = model + offset,
the opposite sign of orvara's `RV_ZP`).

## 7. Parallax

Two different parallaxes appear:

* the **fitted** parallax $\varpi$, one of the five linear parameters (marginalized; its conditional value is the
  blob `ast_plx_mas`);
* the **projection** parallax $\varpi_\mathrm{ref}$ (`plx_ref`) that converts the orbit from AU to mas. To keep the
  model linear in $\mathbf g$ it is held fixed during sampling: either the reference solution's parallax
  ($\mathbf g_\mathrm{ref}[2]$, moved to the MAP by `relinearize`) or, with `star.parallax_mas` and
  `model.orbit_parallax: fixed`, that value.

Configurations: **free** (no `star.parallax_mas`; flat prior, the epoch astrometry alone determines $\varpi$; this is
the default of the software procedure); **Gaussian prior** (`star.parallax_mas: [ϖ, σ]`, `model.parallax_prior: gaussian`;
orvara's choice); a flat prior with a fixed projection value (`parallax_prior: flat`).

## 8. Which companions get an astrometric orbit: `JointModel._decide_astrometry`

With `astrometry: auto` (default), the minimum-mass signature $\alpha_\mathrm{min} = \frac{m\sin i}{M_\star+m}\,a\,\varpi$
(from the guesses $P, K, e$) is compared with the median per-transit error $\sigma_\mathrm{AL}$ of the most precise
astrometric data set: the companion gets $(i,\Omega)$ only if $\alpha_\mathrm{min} \ge$
`astro_auto_threshold` (0.25) × $\sigma_\mathrm{AL}$. Below that the astrometry cannot constrain the orientation, and
a free $(i,\Omega)$ only lets the mass run away to $i\to0°/180°$. The decision and its numbers are printed for each
companion; `astrometry: true/false` overrides it.

## 9. HGCA: `hgca.py`

The three HGCA proper motions are predicted from the same global sky path (rigorous propagation + orbit): a linear
5-parameter fit is applied to the model abscissae at the Hipparcos epochs/scan angles (IAD) and at the DR4 transits
inside the EDR3 window (standing in for the EDR3 scan law); the Hipparcos-Gaia proper motion is the difference of the
two positions over the epoch difference. The prediction is linear in $\mathbf g$ (`HGCAModel.H`, `h0`) plus an orbit
part (`orbit_part`).

* `mode: check` (default for single fits): the prediction at the conditional best $\mathbf g$ is stored as blobs and
  compared with the catalog (χ², figure), without entering the likelihood.
* `mode: likelihood`: the whitened residuals are appended to the linear problem of §5. The HGCA is built from the
  same Hipparcos data and from Gaia data contained in DR4, so with both the IAD and the DR4 epochs this counts that
  information twice; the campaign's Hipparcos runs use this mode deliberately (see [campaigns.md](campaigns.md)).

Approximations: Hip2 epochs stand in for the HGCA's 60/40 Hip1/Hip2 mixture; the HGCA's corrections for non-linear
motion are not re-derived.

## 10. Inclination hemispheres

For a single astrometric companion, $i$ and $180°-i$ (with $\Omega$ changed accordingly) give the same projected
ellipse but opposite senses of motion; only the time-ordering of the epochs distinguishes them, and the RVs do not.
The prior is symmetric about 90°, so any preference comes from the data. The pipeline finds the best fit in each
hemisphere for the strongest companion and reports $\Delta\ln p = \ln p_{i>90} - \ln p_{i<90}$ (posterior odds
≈ $e^{\Delta\ln p}$ for equal-volume hemispheres); the sampler then explores freely from the MAP
([pipeline.md](pipeline.md#4-hemisphere-comparison)).

## 11. N-body model: `nbody.py`

With `model.interactions: nbody` the same sampled elements are read as osculating **Jacobi** elements at
`lambda_ref_jd` (companion $k$ orbits the center of mass of the star and companions $0..k-1$, $GM = G(M_\mathrm{int}+m_k)$,
orvara's convention, so the model reduces exactly to the Keplerian one when the interactions vanish). REBOUND
integrates forwards and backwards from that epoch (WHFast with step `dt_frac` × innermost period, or IAS15), and the
star's barycentric sky position and RV at every epoch enter the same likelihood. Every companion then needs an
orientation (`nbody.geometry`). Vectors in which a companion is ejected during the data span are rejected.

## 12. Reporting conventions: `results.py`, `analysis.py`

* $\omega$ is reported as the argument of periastron of the **stellar** orbit (the $\omega$ of
  $v = K[\cos(\nu+\omega)+e\cos\omega]$);
* $\Omega_\mathrm{NSS} = \Omega_\mathrm{internal} + 180°$ (Gaia non-single-star convention, Halbwachs et al. 2023);
  the internal value is listed too;
* angles are summarized with circular statistics; intervals are the 16th–84th percentiles;
* $m\sin i$ for RV-only companions; $M_\mathrm{Jup}$/$M_\odot$ = 1047.5655 in `results.py` (IAU), and 1047.35 for
  $m\sin i$ / 1047.57 for $m$ in the campaign tables (`analysis.MJ_MSINI`, `MJ_MP`, the values stated in the
  manuscript);
* $M_0$ at the first RV epoch and $T_p = t_0 - P M_0/360°$ in the campaign tables.

## References

Brandt, T. D., et al. 2021, AJ, 162, 186 (orvara); Butkevich, A. G., & Lindegren, L. 2014, A&A, 570, A62;
Michalik, D., Lindegren, L., Hobbs, D., & Lammers, U. 2014, A&A, 571, A85; Brandt, T. D. 2021, ApJS, 254, 42 (HGCA
EDR3); Halbwachs, J.-L., et al. 2023, A&A, 674, A9; van Leeuwen, F. 2007, A&A, 474, 653; Rein, H., & Liu, S.-F.
2012, A&A, 537, A128 (REBOUND).
