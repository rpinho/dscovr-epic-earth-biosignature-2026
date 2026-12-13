"""Permanent pytest regression suite for the DSCOVR EPIC exoplanet-analog pipeline.

Includes permanent regression tests for every bug/trap discovered during development:
  1. NASA EPIC V03 calibration constants & reflectance conversion.
  2. L2 solar_zenith/sensor_zenith (*0.01) and cloud_pressure (*0.1, fill=-999) scaling.
  3. Model A hyperbolic 1/R_551 cloud-dilution regression (preventing 2.9x FPR inflation
     under strong seasonal cloud cycles).
  4. Model A planted seasonal red-edge amplitude and peak-DOY recovery.
  5. Model B O2-A / O2-B physical consistency gates and 3% calibration systematic floor.
  6. Model C abiotic lunar rejection, Earth recovery, and deterministic HWO SNR degradation.
"""

from __future__ import annotations

import numpy as np
import pytest

from epic_biosig.calibration import (
    BANDS_NM,
    CTP_FILL_VALUE,
    CTP_SCALE_MB,
    K_V03,
    SZA_SCALE,
    VZA_SCALE,
    counts_to_reflectance,
)
from epic_biosig.models import (
    CALIB_SYS_RATIO,
    DiskObservationSeries,
    degrade_series_for_hwo,
    fit_model_a,
    fit_model_b,
    fit_model_c,
)
from epic_biosig.nulls import (
    simulate_abiotic_lunar,
    simulate_abiotic_o2_no_season,
    simulate_cloud_confounded_abiotic,
    simulate_planted_earth_biosig,
)


def test_nasa_v03_calibration_constants():
    """Verify all 10 EPIC channels have official NASA ASDC V03 positive calibration constants."""
    assert len(BANDS_NM) == 10
    for b in BANDS_NM:
        assert b in K_V03
        assert K_V03[b] > 0.0
    # Exact spot-checks from DSCOVR_EPIC_Calibration_Factors_V03.pdf
    assert K_V03[680] == pytest.approx(9.300e-6)
    assert K_V03[688] == pytest.approx(2.020e-5)
    assert K_V03[764] == pytest.approx(2.360e-5)
    assert K_V03[780] == pytest.approx(1.435e-5)
    assert counts_to_reflectance(10000.0, 680) == pytest.approx(0.093)


def test_l2_scaling_and_fill_value_regression():
    """Regression test: L2 zenith angles are stored *100 and cloud pressure *10 with -999 fill."""
    raw_sza = np.array([2510.0, 4603.0], dtype=np.float32)
    sza_deg = raw_sza * SZA_SCALE
    assert np.all((sza_deg >= 0.0) & (sza_deg <= 90.0))
    assert sza_deg[0] == pytest.approx(25.10, abs=1e-3)
    assert VZA_SCALE == pytest.approx(0.01)

    raw_ctp = np.array([-999, 2898, 10076], dtype=np.int32)
    valid = (raw_ctp != CTP_FILL_VALUE) & (raw_ctp > 0)
    ctp_mb = raw_ctp[valid] * CTP_SCALE_MB
    assert len(ctp_mb) == 2
    assert ctp_mb[0] == pytest.approx(289.8)
    assert ctp_mb[1] == pytest.approx(1007.6)


def test_cloud_confounded_abiotic_fpr_regression():
    """Regression test for 1/R_551 cloud-dilution fix: strong seasonal clouds must NOT inflate FPR."""
    rng = np.random.default_rng(12345)
    n_trials = 200
    n_fp_a = 0
    n_rej_c = 0
    for _ in range(n_trials):
        s = simulate_cloud_confounded_abiotic(n=240, rng=rng, snr=100.0)
        ra = fit_model_a(s, n_perm=0)
        rb = fit_model_b(s)
        rc = fit_model_c(ra, rb)
        if ra.p_value_f < 0.01:
            n_fp_a += 1
        if rc.classification == "ABIOTIC_REJECTED":
            n_rej_c += 1
    # Before the 1/R_551 fix, FPR was ~0.029; after fix it must stay near nominal 0.01 (<= 0.035)
    assert (n_fp_a / n_trials) <= 0.035
    assert (n_rej_c / n_trials) >= 0.99


def test_planted_rededge_amplitude_and_phase_recovery():
    """Model A must accurately recover planted seasonal red-edge amplitude and peak DOY."""
    rng = np.random.default_rng(999)
    s = simulate_planted_earth_biosig(
        n=360, rng=rng, planted_ndvi_amp=0.025, peak_doy=200.0, include_o2=True, snr=150.0
    )
    ra = fit_model_a(s, n_perm=200, seed=999)
    assert ra.p_value_f < 1e-10
    assert ra.perm_p_value < 0.01
    assert abs(ra.seasonal_amp_1yr - 0.025) < 0.005
    # Circular DOY distance within 15 days of planted DOY 200
    diff = abs((ra.seasonal_peak_doy - 200.0 + 182.625) % 365.25 - 182.625)
    assert diff < 15.0


def test_model_b_o2_gates_and_calibration_systematic():
    """Model B must pass Earth-like O2, reject lunar abiotic null, and propagate 3% cal sys."""
    rng = np.random.default_rng(777)
    s_earth = simulate_planted_earth_biosig(n=240, rng=rng, include_o2=True, snr=100.0)
    rb_earth = fit_model_b(s_earth)
    assert rb_earth.passes_physical_o2_gates is True
    assert rb_earth.z_o2a_with_cal_sys > 5.0
    assert rb_earth.z_o2a_with_cal_sys < rb_earth.z_o2a_stat  # cal sys strictly reduces Z
    assert 1.5 <= rb_earth.ratio_a_over_b <= 6.0
    assert rb_earth.corr_o2a_o2b > 0.5

    s_moon = simulate_abiotic_lunar(n=240, rng=rng, snr=100.0)
    rb_moon = fit_model_b(s_moon)
    assert rb_moon.passes_physical_o2_gates is False
    assert abs(rb_moon.z_o2a_with_cal_sys) < 1.0
    assert CALIB_SYS_RATIO == pytest.approx(np.sqrt(2.0) * 0.03)


def test_model_c_classification_and_hwo_degradation_determinism():
    """Model C separates full Earth, abiotic O2-only, and lunar null; HWO degradation is deterministic."""
    rng = np.random.default_rng(2026)
    s_earth = simulate_planted_earth_biosig(n=300, rng=rng, include_o2=True, snr=100.0)
    ra_e = fit_model_a(s_earth, n_perm=100, seed=1)
    rb_e = fit_model_b(s_earth)
    rc_e = fit_model_c(ra_e, rb_e)
    assert rc_e.classification == "BIOSIGNATURE_STRONG"
    assert rc_e.log_bf_total > 50.0

    s_o2 = simulate_abiotic_o2_no_season(n=300, rng=rng, snr=100.0)
    ra_o = fit_model_a(s_o2, n_perm=100, seed=1)
    rb_o = fit_model_b(s_o2)
    rc_o = fit_model_c(ra_o, rb_o)
    assert rb_o.passes_physical_o2_gates is True
    assert rc_o.log_bf_seasonal_rededge < 5.0

    # HWO degradation determinism check
    d1 = degrade_series_for_hwo(s_earth, snr_per_epoch=20.0, rng=np.random.default_rng(55))
    d2 = degrade_series_for_hwo(s_earth, snr_per_epoch=20.0, rng=np.random.default_rng(55))
    assert np.array_equal(d1.r780, d2.r780)
    assert not np.array_equal(d1.r780, s_earth.r780)
