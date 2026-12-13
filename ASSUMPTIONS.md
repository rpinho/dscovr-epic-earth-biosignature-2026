# ASSUMPTIONS.md — Implicit Assumptions, Proofs & Counterexamples

This document audits every implicit radiometric, geometric, sampling, physical, and statistical assumption in the blind DSCOVR EPIC exoplanet-analog biosignature pipeline (`alien_dscovr_epic_rededge`), written **prior to unblinding** the 2016 Earth dataset.

---

## 1. Radiometric Calibration & Band-Ratio Systematics

### A1.1 Official NASA ASDC V03 Calibration Factors (`K_V03`)
- **Assumption:** Multiplying EPIC L1B `counts/second` by NASA ASDC Version 03 multiplicative factors (`DSCOVR_EPIC_Calibration_Factors_V03.pdf`) converts raw instrument counts into top-of-atmosphere (TOA) reflectance $R_\lambda = \pi I_\lambda / F_{0,\lambda}$ to within $\pm 1\text{–}3\%$ per channel.
- **Verification / Bound:** Official NASA ASDC documentation states 1–3% absolute calibration accuracy. In any two-channel ratio $R_{\lambda_1}/R_{\lambda_2}$, an uncorrelated 3% per-channel systematic produces a worst-case ratio uncertainty of $\sigma_{\text{cal}} = \sqrt{2} \times 0.03 = 0.04243$.
- **How handled:** Model B and Model C explicitly add $\sigma_{\text{cal}} = 0.04243$ in quadrature to the statistical standard error when computing $Z_{\text{O2A}}^{\text{sys}}$, $Z_{\text{O2B}}^{\text{sys}}$, and $\ln \text{BF}_{10}$. Thus a static 3% calibration bias CANNOT trigger a false positive $\text{O}_2$ detection.
- **Counterexample (Jupiter 2016 `Band780nm` anomaly):** In `Zenodo 15288683`, `2016_jupiter_l1b.h5` shows anomalously depressed `Band780nm` net counts (`5.52e5` vs `6.62e6` in `2019_jupiter_l1b.h5`), giving an unphysical `R_764/R_780 = 10.76`. This proves that a single corrupted exposure/co-add can break raw band ratios — which is why Model B requires **both** $D_A > 0$ and $D_B > 0$ in the physical ratio $D_A/D_B \in [1.5, 6.0]$ **and** positive time-series co-variation $\text{Corr}(D_A, D_B) > 0.2$.

### A1.2 Time-Invariance of Calibration Drift Over 2016
- **Assumption:** Relative drift between 680 nm and 780 nm over 12 months (2016) is negligible ($< 0.5\%$) compared to Earth's seasonal vegetation red-edge modulation.
- **Proof / Check:** Geogdzhayev & Marshak (2018, *AMT* 11, 359–368) and Herman et al. (2018) measured EPIC VIS/NIR stability against MODIS/VIIRS and the Moon at $< 0.5\%/\text{yr}$. Moreover, a monotonic linear instrument drift projects onto a linear trend, NOT a periodic 365.25-day boreal-summer harmonic peaking in JJA (DOY 150–250), and would appear identically over ocean-only pixels in our post-unblinding diagnostic falsification check.

---

## 2. Sampling Geometry: CloudSat-Coincident Meridional Curtains vs. Full-Disk Integration

### A2.1 Disk-Representativeness of EPIC–CloudSat Coincident Granules (`Zenodo 14517767`)
- **Assumption:** Averaging EPIC L1B reflectances over all valid daytime pixels (`solar_zenith < 85 deg`, `Earth_mask == 1`) along CloudSat's ascending (~13:30 LST) track in each granule, across ~16 orbits/month × 12 months, approximates a single-pixel disk-integrated exoplanet observation.
- **Concrete Counterexample / Caveat:** CloudSat's track is a narrow meridional curtain (~1.5 km wide, ~2,000–8,000 EPIC pixels spanning latitudes $-82^\circ$ to $+82^\circ$ at ~13:30 local solar time) rather than the full 2D sunlit hemisphere (~2,000,000 pixels spanning dawn-to-dusk). Consequences:
  1. **Higher per-granule variance:** A single meridional curtain can fall almost entirely over the Pacific Ocean (`land_frac ~ 0`) or over Eurasia/Africa (`land_frac ~ 0.6`), producing larger granule-to-granule variance in $\text{NDVI}_{\text{disk}}$ than a full-disk 2D average (which always averages over ~180° of longitude).
  2. **Local-time bias:** Sampling near 13:30 LST has lower mean solar zenith angle than full-disk integration (which includes limb pixels up to $\text{SZA} \to 90^\circ$). Lower SZA slightly reduces the mean airmass factor ($M = \sec\theta_0 + \sec\theta_v$), making our recovered $D_{\text{O2A}}$ and $D_{\text{O2B}}$ slightly **conservative (shallower)** than a full-disk limb-weighted average!
  3. **Within-month clustering:** Streaming the first 16 granules of each monthly tarball samples ~1.5–3 days per month rather than uniformly across all 30 days of the month. Because CloudSat completes ~14.5 orbits/day, 16 granules span $>360^\circ$ of longitude in every month, eliminating longitudinal aliasing, though synoptic weather autocorrelation within a 2-day window can reduce the effective sample size $N_{\text{eff}} < N$. We explicitly flag this in `GRIEF.md` and test monthly-aggregated means as a robustness check!

### A2.2 L2 Metadata Scaling & Fill-Value Integrity
- **Assumption:** `EPIC_L2` variables in `Zenodo 14517767` require explicit scale-factor application (`solar_zenith * 0.01`, `sensor_zenith * 0.01`, `A_band_cloud_pressure * 0.1`) and fill-value masking (`-999`).
- **Proof (Direct Inspection + Permanent Regression Test):** Direct inspection of `DSCOVR_EPIC_20160109003633-CloudSat_2016009001051.nc` showed raw `solar_zenith` in `[2510.0, 4603.0]` and `A_band_cloud_pressure` in `[-999, 10076]`. Failing to multiply by `0.01` would have silently rejected 100% of pixels (`sza < 85`). Locked permanently in `tests/test_pipeline.py::test_l2_scaling_and_fill_value_regression`.

---

## 3. Model A (Seasonal Red-Edge) Statistical & Physical Assumptions

### A3.1 Hyperbolic Cloud Dilution of $\text{NDVI}_{\text{disk}}$
- **Assumption (Original Linear Draft — DISPROVEN by Null Swarm!):** A naive linear regression of $\text{NDVI}_{\text{disk}}$ on continuum brightness $R_{551}$ removes seasonal cloud-fraction confounding.
- **Concrete Counterexample (Caught Pre-Unblinding!):** Under two-component mixing $R_\lambda(c) = (1-c)R_{\lambda,s} + c R_{\lambda,c}$ with spectrally flat clouds ($R_{780,c} \approx R_{680,c}$),
  $$\text{NDVI}(c) = \frac{(1-c)(R_{780,s} - R_{680,s})}{2[(1-c)\bar{R}_s + c \bar{R}_c]} \propto \frac{1 - c}{R_{551}(c)} = \alpha + \frac{\beta}{R_{551}(c)}.$$
  Because $\text{NDVI}(c)$ is **linear in $1/R_{551}$**, not $R_{551}$, our 1,000-trial `cloud_confounded_abiotic_null` (strong $\pm 15\%$ seasonal cloud cycle, zero vegetation) suffered a **2.9× FPR inflation** (`0.0290` at $\alpha = 0.01$) under linear-only regression.
- **Proof of Fix:** Adding centered $1/R_{551}$ to `X_null` reduced the 1,000-trial `cloud_confounded_abiotic_null` FPR from `0.0290` to **`0.0080`** (exact nominal 0.01!). Locked permanently in `tests/test_pipeline.py::test_cloud_confounded_abiotic_fpr_regression`.

### A3.2 Residual Autocorrelation & Permutation Exchangeability
- **Assumption:** Under the seasonal null, permuting timestamps `doy` across granules yields a valid null distribution.
- **Limitation / Counterexample:** If granules within the same month are temporally clustered (2–3 days/month), synoptic weather or orbital longitude autocorrelation makes adjacent granules non-independent, so i.i.d. permutation p-values can be anticonservative relative to month-block permutation. We disclose this and verify monthly-averaged seasonal significance in `GRIEF.md`.

---

## 4. Model B ($\text{O}_2$-A & $\text{O}_2$-B) & Model C (Bayesian / HWO) Assumptions

### A4.1 Abiotic $\text{O}_2$ False Positives
- **Assumption:** Detecting $\text{O}_2$-A (`764/780 nm`) and $\text{O}_2$-B (`688/680 nm`) alone does **not** prove life (photochemical $\text{H}_2\text{O}$ photolysis on M-dwarf planets can build massive abiotic $\text{O}_2$ atmospheres).
- **Numerical Verification:** In our 1,000-trial `abiotic_o2_no_season_null` suite, Model B correctly passes $\text{O}_2$ (`100%`), while Model A rejects seasonal vegetation (`98.8%`) and Model C refuses to issue `BIOSIGNATURE_STRONG` (`98.8%`). Only the **simultaneous** presence of $\text{O}_2$-A + $\text{O}_2$-B + positive $D_A\text{–}D_B$ co-variation + seasonal vegetation red-edge qualifies as `BIOSIGNATURE_STRONG`.

### A4.2 Factorized Likelihood in Model C
- **Assumption:** Model C approximates the joint Bayes factor as the product of four physically distinct terms ($\text{O}_2$-A depth, $\text{O}_2$-B depth, seasonal red-edge $\Delta\text{BIC}/2$, and Fisher-$z$ $D_A\text{–}D_B$ co-variation).
- **Caveat:** $D_A$ and $D_B$ are positively correlated across cloud states, so treating their marginal means as independent slightly double-counts cloud-path variance (though the 3% calibration systematic $\sigma_{\text{cal}} = 0.0424$ dominates $\text{SE}$ by $>5\times$ and is largely independent between the 764/780 and 688/680 filter pairs).

### A4.3 HWO Single-Pixel Noise Model
- **Assumption:** `degrade_series_for_hwo` injects independent Gaussian noise $\sigma_\lambda = R_\lambda / \text{SNR}$ per channel per epoch (photon-shot / read-noise limited direct-imaging exoplanet photometry, ignoring coronagraphic speckle systematics). Real HWO speckle residuals could correlate across nearby wavelengths (`764/780 nm`), which would partially cancel in narrowband ratios but could degrade broad `680/780 nm` red-edge slopes.
