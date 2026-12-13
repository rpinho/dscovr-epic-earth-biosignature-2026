"""Official NASA ASDC DSCOVR EPIC Level 1B Version 03 calibration constants.

Source:
    NASA Atmospheric Science Data Center (ASDC),
    DSCOVR_EPIC_Calibration_Factors_V03.pdf
    https://asdc.larc.nasa.gov/documents/dscovr/DSCOVR_EPIC_Calibration_Factors_V03.pdf
    Stated radiometric accuracy: 1-3%.

Usage:
    Reflectance = counts_per_second * K_V03[band_nm]
"""

from __future__ import annotations

BANDS_NM: tuple[int, ...] = (317, 325, 340, 388, 443, 551, 680, 688, 764, 780)

# Multiplicative calibration factors converting EPIC L1A/L1B counts/second to
# top-of-atmosphere reflectance factor (I * pi / F_0, i.e., cos(SZA)*BRF).
K_V03: dict[int, float] = {
    317: 1.216e-4,  # 317.4 nm
    325: 1.111e-4,
    340: 1.975e-5,
    388: 2.685e-5,
    443: 8.340e-6,
    551: 6.660e-6,
    680: 9.300e-6,
    688: 2.020e-5,
    764: 2.360e-5,
    780: 1.435e-5,
}

# Published NASA DSCOVR EPIC Lunar Calibration Reference (abiotic negative control):
# Geogdzhayev & Marshak (2018), Atmos. Meas. Tech., 11, 359-368;
# Marshak et al. (2018), BAMS, 99(9), 1829-1850.
# Lunar surface has smooth silicate red slope (~8-10% rise from 680 to 780 nm,
# i.e. NDVI_moon ~ +0.04 to +0.05 with ZERO seasonal variation) and ZERO O2
# absorption (R_764/R_780 ~ 0.995 +/- 0.015, R_688/R_680 ~ 1.005 +/- 0.015).
LUNAR_REF = {
    "source": "Geogdzhayev & Marshak (2018) AMT 11, 359-368; Marshak et al. (2018) BAMS",
    "r764_over_r780_mean": 0.995,
    "r764_over_r780_sd": 0.015,
    "r688_over_r680_mean": 1.005,
    "r688_over_r680_sd": 0.015,
    "r780_over_r680_mean": 1.090,
    "r780_over_r680_sd": 0.020,
    "seasonal_ndvi_amp": 0.0,
}

# L2 scale factors and fill values verified directly on NASA EPIC L2 granules
SZA_SCALE: float = 0.01
VZA_SCALE: float = 0.01
CTP_SCALE_MB: float = 0.1
CTP_FILL_VALUE: int = -999


def counts_to_reflectance(counts: float, band_nm: int) -> float:
    """Convert EPIC L1B counts/second to TOA reflectance."""
    return float(counts) * K_V03[band_nm]
