"""Synthetic null, cloud-confounded control, and planted-injection verification suite.

Runs 4,500+ randomized trials BEFORE unblinding any real Earth target data:
  1. abiotic_lunar_null (1,000 trials): smooth lunar silicate spectrum, zero O2, zero season.
  2. cloud_confounded_abiotic_null (1,000 trials): strong seasonal cloud cycle, zero red-edge, zero O2.
  3. abiotic_o2_no_season_null (1,000 trials): photochemical abiotic O2, zero vegetation season.
  4. planted_rededge_injection (500 trials): known seasonal red-edge under clouds -> recovery check.
  5. planted_earth_biosig_injection (1,000 trials): full Earth-analog biosignature recovery.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

from .models import (
    OMEGA_YEAR,
    DiskObservationSeries,
    fit_model_a,
    fit_model_b,
    fit_model_c,
)


def _make_time_grid(n: int, rng: np.random.Generator) -> np.ndarray:
    """Realistic 12-month sampling grid (30 obs/month) matching EPIC-CloudSat cadence."""
    months = np.repeat(np.arange(12), n // 12)
    if len(months) < n:
        months = np.concatenate([months, np.arange(n - len(months))])
    base = months * 30.4375 + rng.uniform(0.5, 29.5, size=n)
    return np.sort(np.clip(base, 1.0, 365.0))


def simulate_abiotic_lunar(n: int, rng: np.random.Generator, snr: float = 100.0) -> DiskObservationSeries:
    """Abiotic lunar-like silicate world: smooth red slope, zero O2, zero seasonal cycle."""
    doy = _make_time_grid(n, rng)
    # Phase/libration brightness modulation (achromatic)
    albedo = rng.uniform(0.08, 0.14, size=n)
    r443 = albedo * 0.72
    r551 = albedo * 0.86
    r680 = albedo * 1.00
    r688 = r680 * (1.005 + rng.normal(0.0, 0.004, size=n))
    r780 = r680 * (1.090 + rng.normal(0.0, 0.005, size=n))
    r764 = r780 * (0.995 + rng.normal(0.0, 0.004, size=n))

    def _noise(x: np.ndarray) -> np.ndarray:
        return np.maximum(x + rng.normal(0.0, x / snr), 1e-4)

    return DiskObservationSeries(
        doy=doy,
        r443=_noise(r443),
        r551=_noise(r551),
        r680=_noise(r680),
        r688=_noise(r688),
        r764=_noise(r764),
        r780=_noise(r780),
    )


def simulate_cloud_confounded_abiotic(
    n: int,
    rng: np.random.Generator,
    snr: float = 100.0,
) -> DiskObservationSeries:
    """Adversarial abiotic ocean+rock planet with strong seasonal cloud cycle, zero red-edge, zero O2.

    Because ocean+rock has a slight non-zero static NDVI and clouds have NDVI ~ 0,
    a seasonal cloud cycle creates a spurious seasonal NDVI signal UNLESS Model A's
    cloud regression removes it.
    """
    doy = _make_time_grid(n, rng)
    # Strong seasonal cloud cycle (amplitude 0.15 peaking at DOY 190) + random weather
    c_frac = np.clip(
        0.55 + 0.15 * np.cos(OMEGA_YEAR * (doy - 190.0)) + rng.normal(0.0, 0.10, size=n),
        0.10,
        0.95,
    )
    # Abiotic surface: dark ocean + slight silicate rock (NO vegetation, NO season)
    r443_s, r551_s, r680_s, r780_s = 0.12, 0.09, 0.075, 0.080
    # Bright spectrally white clouds
    r443_c, r551_c, r680_c, r780_c = 0.55, 0.55, 0.54, 0.54

    r443 = (1.0 - c_frac) * r443_s + c_frac * r443_c
    r551 = (1.0 - c_frac) * r551_s + c_frac * r551_c
    r680 = (1.0 - c_frac) * r680_s + c_frac * r680_c
    r780 = (1.0 - c_frac) * r780_s + c_frac * r780_c
    # Zero O2 absorption
    r688 = r680 * (1.0 + rng.normal(0.0, 0.003, size=n))
    r764 = r780 * (1.0 + rng.normal(0.0, 0.003, size=n))

    def _noise(x: np.ndarray) -> np.ndarray:
        return np.maximum(x + rng.normal(0.0, x / snr), 1e-4)

    return DiskObservationSeries(
        doy=doy,
        r443=_noise(r443),
        r551=_noise(r551),
        r680=_noise(r680),
        r688=_noise(r688),
        r764=_noise(r764),
        r780=_noise(r780),
    )


def simulate_abiotic_o2_no_season(
    n: int,
    rng: np.random.Generator,
    snr: float = 100.0,
) -> DiskObservationSeries:
    """Abiotic O2 planet (e.g., photochemical H2O loss) with clouds, ZERO seasonal red-edge."""
    doy = _make_time_grid(n, rng)
    c_frac = np.clip(0.55 + rng.normal(0.0, 0.14, size=n), 0.10, 0.95)
    ctp_norm = np.clip(1.0 - 0.55 * c_frac + rng.normal(0.0, 0.08, size=n), 0.25, 1.15)

    r443 = (1.0 - c_frac) * 0.14 + c_frac * 0.52
    r551 = (1.0 - c_frac) * 0.10 + c_frac * 0.52
    r680 = (1.0 - c_frac) * 0.09 + c_frac * 0.51
    r780 = (1.0 - c_frac) * 0.095 + c_frac * 0.51

    # O2-A and O2-B co-vary with effective photon path (ctp_norm)
    d_a = np.clip(0.58 * ctp_norm, 0.05, 0.85)
    d_b = np.clip(0.21 * ctp_norm, 0.02, 0.50)
    r764 = r780 * (1.0 - d_a)
    r688 = r680 * (1.0 - d_b)

    def _noise(x: np.ndarray) -> np.ndarray:
        return np.maximum(x + rng.normal(0.0, x / snr), 1e-4)

    return DiskObservationSeries(
        doy=doy,
        r443=_noise(r443),
        r551=_noise(r551),
        r680=_noise(r680),
        r688=_noise(r688),
        r764=_noise(r764),
        r780=_noise(r780),
    )


def simulate_planted_earth_biosig(
    n: int,
    rng: np.random.Generator,
    planted_ndvi_amp: float = 0.020,
    peak_doy: float = 200.0,
    include_o2: bool = True,
    snr: float = 100.0,
) -> DiskObservationSeries:
    """Planted Earth-analog biosignature with seasonal vegetation red-edge under clouds."""
    doy = _make_time_grid(n, rng)
    c_frac = np.clip(0.55 + rng.normal(0.0, 0.14, size=n), 0.10, 0.92)
    ctp_norm = np.clip(1.0 - 0.55 * c_frac + rng.normal(0.0, 0.08, size=n), 0.25, 1.15)

    r443 = (1.0 - c_frac) * 0.14 + c_frac * 0.52
    r551 = (1.0 - c_frac) * 0.11 + c_frac * 0.52
    r680 = (1.0 - c_frac) * 0.095 + c_frac * 0.51

    # Planted disk-integrated vegetation red-edge seasonal modulation
    # Base red-edge + seasonal cosine peaking at peak_doy
    ndvi_target = 0.030 * (1.0 - c_frac) + planted_ndvi_amp * np.cos(OMEGA_YEAR * (doy - peak_doy))
    r780 = r680 * (1.0 + ndvi_target) / np.maximum(1.0 - ndvi_target, 0.1)

    if include_o2:
        d_a = np.clip(0.58 * ctp_norm, 0.05, 0.85)
        d_b = np.clip(0.21 * ctp_norm, 0.02, 0.50)
    else:
        d_a = rng.normal(0.0, 0.003, size=n)
        d_b = rng.normal(0.0, 0.003, size=n)

    r764 = r780 * (1.0 - d_a)
    r688 = r680 * (1.0 - d_b)

    def _noise(x: np.ndarray) -> np.ndarray:
        return np.maximum(x + rng.normal(0.0, x / snr), 1e-4)

    return DiskObservationSeries(
        doy=doy,
        r443=_noise(r443),
        r551=_noise(r551),
        r680=_noise(r680),
        r688=_noise(r688),
        r764=_noise(r764),
        r780=_noise(r780),
    )


def run_null_and_injection_suite(
    n_obs: int = 360,
    n_lunar: int = 1000,
    n_cloud_conf: int = 1000,
    n_o2_noseason: int = 1000,
    n_rededge_inj: int = 500,
    n_earth_inj: int = 1000,
    seed: int = 20261213,
) -> dict:
    """Execute >=4,500 pre-unblinding null, control, and injection recovery trials."""
    rng = np.random.default_rng(seed)

    def _eval_batch(sim_fn, n_trials: int) -> dict:
        p_a = np.empty(n_trials)
        amp_a = np.empty(n_trials)
        peak_a = np.empty(n_trials)
        pass_b = np.empty(n_trials, dtype=bool)
        lbf_c = np.empty(n_trials)
        strong_c = np.empty(n_trials, dtype=bool)
        rejected_c = np.empty(n_trials, dtype=bool)
        for i in range(n_trials):
            s = sim_fn()
            ra = fit_model_a(s, n_perm=0)
            rb = fit_model_b(s)
            rc = fit_model_c(ra, rb)
            p_a[i] = ra.p_value_f
            amp_a[i] = ra.seasonal_amp_1yr
            peak_a[i] = ra.seasonal_peak_doy
            pass_b[i] = rb.passes_physical_o2_gates
            lbf_c[i] = rc.log_bf_total
            strong_c[i] = rc.classification == "BIOSIGNATURE_STRONG"
            rejected_c[i] = rc.classification == "ABIOTIC_REJECTED"
        return {
            "n_trials": n_trials,
            "model_a_p_lt_0p01_rate": float(np.mean(p_a < 0.01)),
            "model_a_p_lt_0p001_rate": float(np.mean(p_a < 0.001)),
            "model_a_amp_median": float(np.median(amp_a)),
            "model_a_peak_doy_median": float(np.median(peak_a)),
            "model_b_o2_pass_rate": float(np.mean(pass_b)),
            "model_c_lbf_median": float(np.median(lbf_c)),
            "model_c_lbf_p05": float(np.percentile(lbf_c, 5)),
            "model_c_lbf_p95": float(np.percentile(lbf_c, 95)),
            "model_c_strong_rate": float(np.mean(strong_c)),
            "model_c_rejected_rate": float(np.mean(rejected_c)),
        }

    results = {
        "seed": seed,
        "n_obs_per_trial": n_obs,
        "total_trials": n_lunar + n_cloud_conf + n_o2_noseason + n_rededge_inj + n_earth_inj,
        "abiotic_lunar_null": _eval_batch(lambda: simulate_abiotic_lunar(n_obs, rng), n_lunar),
        "cloud_confounded_abiotic_null": _eval_batch(
            lambda: simulate_cloud_confounded_abiotic(n_obs, rng), n_cloud_conf
        ),
        "abiotic_o2_no_season_null": _eval_batch(
            lambda: simulate_abiotic_o2_no_season(n_obs, rng), n_o2_noseason
        ),
        "planted_rededge_only_injection": _eval_batch(
            lambda: simulate_planted_earth_biosig(
                n_obs, rng, planted_ndvi_amp=0.020, peak_doy=200.0, include_o2=False, snr=100.0
            ),
            n_rededge_inj,
        ),
        "planted_full_earth_biosig_injection": _eval_batch(
            lambda: simulate_planted_earth_biosig(
                n_obs, rng, planted_ndvi_amp=0.020, peak_doy=200.0, include_o2=True, snr=100.0
            ),
            n_earth_inj,
        ),
    }
    return results


def main() -> None:
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("results/pre_unblind_nulls.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    res = run_null_and_injection_suite()
    out_path.write_text(json.dumps(res, indent=2) + "\n")
    print(f"Wrote {res['total_trials']} pre-unblinding trials to {out_path}")
    for k, v in res.items():
        if isinstance(v, dict):
            print(
                f"  {k:36s}: A(p<0.01)={v['model_a_p_lt_0p01_rate']:.4f}, "
                f"B(O2)={v['model_b_o2_pass_rate']:.4f}, "
                f"C(strong)={v['model_c_strong_rate']:.4f}, "
                f"C(rej)={v['model_c_rejected_rate']:.4f}, "
                f"med_lnBF={v['model_c_lbf_median']:+.2f}"
            )


if __name__ == "__main__":
    main()
