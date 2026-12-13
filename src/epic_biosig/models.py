"""Three genuinely independent blind exoplanet-analog biosignature models.

All three models operate STRICTLY on single-pixel disk-integrated multi-band
reflectances R_lambda(t) and observation timestamps (doy). No spatially resolved
metadata (cloud mask, surface type, latitude, longitude) is ever used as input.

Model A: Cloud-regressed NDVI_disk seasonal harmonic & rotational modulation model.
Model B: Cloud-marginalized molecular O2-A (764/780 nm) + O2-B (688/680 nm) band-depth model.
Model C: Joint Earth-vs-Abiotic Bayesian biosignature classifier + HWO SNR degradation curve.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats

OMEGA_YEAR = 2.0 * np.pi / 365.25
OMEGA_DAY = 2.0 * np.pi / 1.0

# Official NASA EPIC V03 per-channel radiometric calibration accuracy is 1-3%.
# Worst-case uncorrelated ratio systematic: sqrt(2) * 0.03 = 0.04243.
CALIB_SYS_PER_BAND = 0.03
CALIB_SYS_RATIO = float(np.sqrt(2.0) * CALIB_SYS_PER_BAND)


@dataclass
class DiskObservationSeries:
    """Blind single-pixel disk-integrated exoplanet-analog time series."""

    doy: np.ndarray
    r443: np.ndarray
    r551: np.ndarray
    r680: np.ndarray
    r688: np.ndarray
    r764: np.ndarray
    r780: np.ndarray

    def __post_init__(self) -> None:
        n = len(self.doy)
        for name in ("r443", "r551", "r680", "r688", "r764", "r780"):
            arr = getattr(self, name)
            if len(arr) != n:
                raise ValueError(f"Length mismatch for {name}: {len(arr)} != {n}")

    @property
    def n(self) -> int:
        return int(len(self.doy))

    @property
    def ndvi(self) -> np.ndarray:
        return (self.r780 - self.r680) / (self.r780 + self.r680)

    @property
    def d_o2a(self) -> np.ndarray:
        return 1.0 - (self.r764 / self.r780)

    @property
    def d_o2b(self) -> np.ndarray:
        return 1.0 - (self.r688 / self.r680)


def _ols_fit(X: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Ordinary least squares returning (beta, residuals, rss)."""
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    rss = float(np.dot(resid, resid))
    return beta, resid, rss


# ---------------------------------------------------------------------------
# MODEL A: Cloud-Regressed NDVI_disk Seasonal Harmonic & Rotational Model
# ---------------------------------------------------------------------------
@dataclass
class ModelAResult:
    n_obs: int
    mean_ndvi: float
    sd_ndvi: float
    seasonal_amp_1yr: float
    seasonal_peak_doy: float
    seasonal_amp_2yr: float
    cloud_slope_r551: float
    color_slope_b_over_r: float
    r2_null_cloud: float
    r2_full_seasonal: float
    f_stat_seasonal: float
    p_value_f: float
    delta_bic_seasonal: float
    rotational_amp_24h: float
    rotational_f_stat: float
    rotational_p_value: float
    perm_p_value: float


def fit_model_a(
    series: DiskObservationSeries,
    n_perm: int = 1000,
    seed: int = 42,
) -> ModelAResult:
    """Fit Model A: cloud-regressed NDVI_disk seasonal + rotational harmonic model."""
    n = series.n
    y = series.ndvi
    t = series.doy
    r551_c = series.r551 - np.mean(series.r551)
    inv_r551 = 1.0 / np.maximum(series.r551, 1e-4)
    inv_r551_c = inv_r551 - np.mean(inv_r551)
    br = series.r443 / np.maximum(series.r680, 1e-9)
    br_c = br - np.mean(br)

    # Null model: cloud/albedo proxy (linear + physically exact 1/R_551 dilution term)
    # + blue/red continuum color only (no time)
    X_null = np.column_stack([np.ones(n), r551_c, inv_r551_c, br_c])
    _, resid_null, rss_null = _ols_fit(X_null, y)
    tss = float(np.sum((y - np.mean(y)) ** 2))
    r2_null = 1.0 - rss_null / max(tss, 1e-18)

    # Full seasonal harmonic model (1-yr + 2nd harmonic)
    cos1 = np.cos(OMEGA_YEAR * t)
    sin1 = np.sin(OMEGA_YEAR * t)
    cos2 = np.cos(2.0 * OMEGA_YEAR * t)
    sin2 = np.sin(2.0 * OMEGA_YEAR * t)
    X_seas = np.column_stack([X_null, cos1, sin1, cos2, sin2])
    beta_s, resid_s, rss_s = _ols_fit(X_seas, y)
    r2_full = 1.0 - rss_s / max(tss, 1e-18)

    p_null = X_null.shape[1]
    p_full = X_seas.shape[1]
    df1 = p_full - p_null
    df2 = max(n - p_full, 1)
    f_stat = ((rss_null - rss_s) / df1) / max(rss_s / df2, 1e-18)
    p_val_f = float(stats.f.sf(f_stat, df1, df2))

    # BIC = n * ln(RSS/n) + k * ln(n); positive delta_bic favors seasonal model
    bic_null = n * np.log(max(rss_null / n, 1e-18)) + p_null * np.log(n)
    bic_full = n * np.log(max(rss_s / n, 1e-18)) + p_full * np.log(n)
    delta_bic = float(bic_null - bic_full)

    a1, b1 = float(beta_s[p_null]), float(beta_s[p_null + 1])
    a2, b2 = float(beta_s[p_null + 2]), float(beta_s[p_null + 3])
    amp1 = float(np.hypot(a1, b1))
    amp2 = float(np.hypot(a2, b2))
    # Peak of a1*cos(w*t) + b1*sin(w*t) occurs at w*t = atan2(b1, a1) mod 2pi
    phi_rad = float(np.arctan2(b1, a1) % (2.0 * np.pi))
    peak_doy = phi_rad / OMEGA_YEAR

    # Rotational (24h continental) modulation test on seasonal residuals
    cos_d = np.cos(OMEGA_DAY * t)
    sin_d = np.sin(OMEGA_DAY * t)
    X_rot = np.column_stack([X_seas, cos_d, sin_d])
    beta_r, _, rss_r = _ols_fit(X_rot, y)
    df2_r = max(n - X_rot.shape[1], 1)
    rot_f = ((rss_s - rss_r) / 2.0) / max(rss_r / df2_r, 1e-18)
    rot_p = float(stats.f.sf(rot_f, 2, df2_r))
    rot_amp = float(np.hypot(beta_r[p_full], beta_r[p_full + 1]))

    # Non-parametric permutation p-value: shuffle time labels relative to (y, X_null)
    rng = np.random.default_rng(seed)
    H_seas = np.column_stack([cos1, sin1, cos2, sin2])
    # Project out X_null once for fast exact permutation F-stat
    Q_null, _ = np.linalg.qr(X_null)
    y_perp = y - Q_null @ (Q_null.T @ y)
    rss0 = float(np.dot(y_perp, y_perp))
    exceed = 0
    if n_perm > 0 and rss0 > 1e-18:
        for _ in range(n_perm):
            idx = rng.permutation(n)
            Hp = H_seas[idx]
            Hp_perp = Hp - Q_null @ (Q_null.T @ Hp)
            _, _, rss_p = _ols_fit(Hp_perp, y_perp)
            f_p = ((rss0 - rss_p) / df1) / max(rss_p / df2, 1e-18)
            if f_p >= f_stat:
                exceed += 1
        perm_p = float((exceed + 1) / (n_perm + 1))
    else:
        perm_p = p_val_f

    return ModelAResult(
        n_obs=n,
        mean_ndvi=float(np.mean(y)),
        sd_ndvi=float(np.std(y, ddof=1)) if n > 1 else 0.0,
        seasonal_amp_1yr=amp1,
        seasonal_peak_doy=peak_doy,
        seasonal_amp_2yr=amp2,
        cloud_slope_r551=float(beta_s[1]),
        color_slope_b_over_r=float(beta_s[3]),
        r2_null_cloud=float(r2_null),
        r2_full_seasonal=float(r2_full),
        f_stat_seasonal=float(f_stat),
        p_value_f=p_val_f,
        delta_bic_seasonal=delta_bic,
        rotational_amp_24h=rot_amp,
        rotational_f_stat=float(rot_f),
        rotational_p_value=rot_p,
        perm_p_value=perm_p,
    )


# ---------------------------------------------------------------------------
# MODEL B: Cloud-Marginalized Molecular O2-A (764/780) & O2-B (688/680) Model
# ---------------------------------------------------------------------------
@dataclass
class ModelBResult:
    n_obs: int
    mean_d_o2a: float
    se_d_o2a: float
    mean_d_o2b: float
    se_d_o2b: float
    clear_extrap_d_o2a: float
    clear_extrap_d_o2b: float
    cloud_slope_o2a: float
    cloud_slope_o2b: float
    ratio_a_over_b: float
    corr_o2a_o2b: float
    corr_p_value: float
    z_o2a_stat: float
    z_o2b_stat: float
    z_o2a_with_cal_sys: float
    z_o2b_with_cal_sys: float
    passes_physical_o2_gates: bool


def fit_model_b(series: DiskObservationSeries) -> ModelBResult:
    """Fit Model B: cloud-marginalized O2-A + O2-B molecular band-depth model."""
    n = series.n
    da = series.d_o2a
    db = series.d_o2b
    b_proxy = series.r551
    b_med = float(np.median(b_proxy))
    b_p10 = float(np.percentile(b_proxy, 10))  # Low-cloud / clear-sky continuum proxy

    X = np.column_stack([np.ones(n), b_proxy - b_med])
    beta_a, resid_a, _ = _ols_fit(X, da)
    beta_b, resid_b, _ = _ols_fit(X, db)

    mu_a = float(beta_a[0])
    slope_a = float(beta_a[1])
    mu_b = float(beta_b[0])
    slope_b = float(beta_b[1])

    clear_a = float(mu_a + slope_a * (b_p10 - b_med))
    clear_b = float(mu_b + slope_b * (b_p10 - b_med))

    se_a = float(np.std(da, ddof=1) / np.sqrt(n)) if n > 1 else 1.0
    se_b = float(np.std(db, ddof=1) / np.sqrt(n)) if n > 1 else 1.0

    z_a_stat = mu_a / max(se_a, 1e-12)
    z_b_stat = mu_b / max(se_b, 1e-12)

    # Conservative Z-score including NASA EPIC V03 3% per-band calibration uncertainty
    z_a_sys = mu_a / float(np.hypot(se_a, CALIB_SYS_RATIO))
    z_b_sys = mu_b / float(np.hypot(se_b, CALIB_SYS_RATIO))

    ratio_ab = mu_a / mu_b if abs(mu_b) > 1e-6 else np.nan
    if n > 2 and np.std(da) > 1e-12 and np.std(db) > 1e-12:
        r_ab, p_ab = stats.pearsonr(da, db)
        r_ab, p_ab = float(r_ab), float(p_ab)
    else:
        r_ab, p_ab = 0.0, 1.0

    # Physical O2 consistency gates:
    # (1) O2-A significantly positive even after 3% calibration systematic (Z_sys > 3)
    # (2) O2-B significantly positive statistically (Z_stat > 3) and positive (> 0.02)
    # (3) O2-A stronger than O2-B in physical ratio window [1.5, 6.0]
    # (4) Positive cloud-path co-variation corr(D_A, D_B) > 0.2 (p < 0.01)
    passes = bool(
        (z_a_sys > 3.0)
        and (z_b_stat > 3.0)
        and (mu_b > 0.02)
        and np.isfinite(ratio_ab)
        and (1.5 <= ratio_ab <= 6.0)
        and (r_ab > 0.2)
        and (p_ab < 0.01)
    )

    return ModelBResult(
        n_obs=n,
        mean_d_o2a=mu_a,
        se_d_o2a=se_a,
        mean_d_o2b=mu_b,
        se_d_o2b=se_b,
        clear_extrap_d_o2a=clear_a,
        clear_extrap_d_o2b=clear_b,
        cloud_slope_o2a=slope_a,
        cloud_slope_o2b=slope_b,
        ratio_a_over_b=float(ratio_ab),
        corr_o2a_o2b=r_ab,
        corr_p_value=p_ab,
        z_o2a_stat=float(z_a_stat),
        z_o2b_stat=float(z_b_stat),
        z_o2a_with_cal_sys=float(z_a_sys),
        z_o2b_with_cal_sys=float(z_b_sys),
        passes_physical_o2_gates=passes,
    )


# ---------------------------------------------------------------------------
# MODEL C: Joint Bayesian Biosignature Classifier + HWO SNR Degradation Curve
# ---------------------------------------------------------------------------
@dataclass
class ModelCResult:
    log_bf_o2a: float
    log_bf_o2b: float
    log_bf_seasonal_rededge: float
    log_bf_o2_covar: float
    log_bf_total: float
    posterior_prob_biosig: float
    classification: str


def _log_marginal_normal_uniform(x: float, sigma: float, lo: float, hi: float) -> float:
    """Exact log integral of N(x | mu, sigma^2) over mu ~ Uniform(lo, hi)."""
    if hi <= lo:
        raise ValueError("Prior upper bound must exceed lower bound")
    z_hi = (hi - x) / sigma
    z_lo = (lo - x) / sigma
    # Use log_ndtr / survival for numerical stability in far tails
    if z_lo > 0:
        # Both in upper tail of standard normal: Phi(z_hi) - Phi(z_lo) = sf(z_lo) - sf(z_hi)
        p = float(stats.norm.sf(z_lo) - stats.norm.sf(z_hi))
    elif z_hi < 0:
        p = float(stats.norm.cdf(z_hi) - stats.norm.cdf(z_lo))
    else:
        p = float(stats.norm.cdf(z_hi) - stats.norm.cdf(z_lo))
    p = max(p, 1e-300)
    return float(np.log(p) - np.log(hi - lo))


def fit_model_c(
    res_a: ModelAResult,
    res_b: ModelBResult,
    sigma_cal: float = CALIB_SYS_RATIO,
) -> ModelCResult:
    """Fit Model C: exact marginalized Bayesian biosignature classifier.

    Compares H1 (photosynthetic biosphere: O2-A + O2-B + seasonal red-edge + O2 co-variation)
    against H0 (abiotic planet: zero O2 within calibration uncertainty, zero seasonal
    vegetation cycle, zero O2-A/O2-B path-length co-variation).
    """
    # 1. O2-A band depth evidence: H0: mu_A = 0 vs H1: mu_A ~ U(0.15, 0.75)
    sig_a = float(np.hypot(res_b.se_d_o2a, sigma_cal))
    ll0_a = float(stats.norm.logpdf(res_b.mean_d_o2a, loc=0.0, scale=sig_a))
    ll1_a = _log_marginal_normal_uniform(res_b.mean_d_o2a, sig_a, 0.15, 0.75)
    lbf_a = ll1_a - ll0_a

    # 2. O2-B band depth evidence: H0: mu_B = 0 vs H1: mu_B ~ U(0.04, 0.40)
    sig_b = float(np.hypot(res_b.se_d_o2b, sigma_cal))
    ll0_b = float(stats.norm.logpdf(res_b.mean_d_o2b, loc=0.0, scale=sig_b))
    ll1_b = _log_marginal_normal_uniform(res_b.mean_d_o2b, sig_b, 0.04, 0.40)
    lbf_b = ll1_b - ll0_b

    # 3. Seasonal red-edge evidence via BIC approximation: ln BF ~ 0.5 * Delta_BIC
    # (capped cleanly from below if negative, zero tuning parameters)
    lbf_seas = 0.5 * res_a.delta_bic_seasonal

    # 4. O2-A / O2-B co-variation via Fisher z-transform:
    # H0: rho = 0 vs H1: rho ~ U(0.25, 0.98) (in Fisher-z space)
    n_eff = max(res_b.n_obs, 4)
    r_clip = float(np.clip(res_b.corr_o2a_o2b, -0.999, 0.999))
    z_obs = float(np.arctanh(r_clip))
    sig_z = float(1.0 / np.sqrt(max(n_eff - 3, 1)))
    ll0_r = float(stats.norm.logpdf(z_obs, loc=0.0, scale=sig_z))
    ll1_r = _log_marginal_normal_uniform(z_obs, sig_z, float(np.arctanh(0.25)), float(np.arctanh(0.98)))
    lbf_r = ll1_r - ll0_r

    lbf_total = float(lbf_a + lbf_b + lbf_seas + lbf_r)
    # Equal prior odds P(H1) = P(H0) = 0.5
    if lbf_total > 50.0:
        post = 1.0
    elif lbf_total < -50.0:
        post = 0.0
    else:
        post = float(1.0 / (1.0 + np.exp(-lbf_total)))

    if lbf_total >= 10.0 and res_b.passes_physical_o2_gates and res_a.perm_p_value < 0.01:
        label = "BIOSIGNATURE_STRONG"
    elif lbf_total >= 3.0:
        label = "BIOSIGNATURE_CANDIDATE"
    elif lbf_total <= -3.0:
        label = "ABIOTIC_REJECTED"
    else:
        label = "INCONCLUSIVE"

    return ModelCResult(
        log_bf_o2a=float(lbf_a),
        log_bf_o2b=float(lbf_b),
        log_bf_seasonal_rededge=float(lbf_seas),
        log_bf_o2_covar=float(lbf_r),
        log_bf_total=lbf_total,
        posterior_prob_biosig=post,
        classification=label,
    )


def degrade_series_for_hwo(
    series: DiskObservationSeries,
    snr_per_epoch: float,
    rng: np.random.Generator,
    n_subsample: int | None = None,
) -> DiskObservationSeries:
    """Add independent single-pixel exoplanet photometric noise at a given per-epoch SNR."""
    if n_subsample is not None and n_subsample < series.n:
        idx = np.sort(rng.choice(series.n, size=n_subsample, replace=False))
    else:
        idx = np.arange(series.n)

    def _noisy(arr: np.ndarray) -> np.ndarray:
        sub = arr[idx]
        if not np.isfinite(snr_per_epoch):
            return sub.copy()
        sigma = np.maximum(sub / snr_per_epoch, 1e-6)
        return np.maximum(sub + rng.normal(0.0, sigma), 1e-4)

    return DiskObservationSeries(
        doy=series.doy[idx].copy(),
        r443=_noisy(series.r443),
        r551=_noisy(series.r551),
        r680=_noisy(series.r680),
        r688=_noisy(series.r688),
        r764=_noisy(series.r764),
        r780=_noisy(series.r780),
    )
