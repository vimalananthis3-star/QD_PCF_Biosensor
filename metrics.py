"""Metric definitions for plasmonic/PCF biosensor analysis."""

from __future__ import annotations

import math
from typing import Iterable, Tuple

import numpy as np
import pandas as pd


def wavelength_sensitivity(lambda_1_nm, lambda_2_nm, n_1, n_2):
    dn = float(n_2) - float(n_1)
    if dn == 0:
        raise ValueError("Refractive-index difference cannot be zero.")
    return (float(lambda_2_nm) - float(lambda_1_nm)) / dn


def interval_sensitivities(ri: Iterable[float], resonance_nm: Iterable[float]) -> np.ndarray:
    ri = np.asarray(list(ri), dtype=float)
    wl = np.asarray(list(resonance_nm), dtype=float)
    if len(ri) != len(wl) or len(ri) < 2:
        raise ValueError("RI and resonance arrays must have equal length >= 2.")
    return np.diff(wl) / np.diff(ri)


def regression_sensitivity(ri: Iterable[float], resonance_nm: Iterable[float]) -> Tuple[float, float]:
    ri = np.asarray(list(ri), dtype=float)
    wl = np.asarray(list(resonance_nm), dtype=float)
    p = np.polyfit(ri, wl, 1)
    pred = np.polyval(p, ri)
    ss_res = np.sum((wl - pred) ** 2)
    ss_tot = np.sum((wl - np.mean(wl)) ** 2)
    r2 = 1.0 - ss_res / ss_tot if ss_tot else 1.0
    return float(p[0]), float(r2)


def figure_of_merit(sensitivity_nm_per_riu, fwhm_nm):
    if float(fwhm_nm) <= 0:
        raise ValueError("FWHM must be positive.")
    return float(sensitivity_nm_per_riu) / float(fwhm_nm)


def spectral_detection_accuracy(fwhm_nm):
    """
    Spectral DA used in some SPR literature.

    Unit is nm^-1. It must not be represented as a percentage.
    """
    if float(fwhm_nm) <= 0:
        raise ValueError("FWHM must be positive.")
    return 1.0 / float(fwhm_nm)


def classification_accuracy_percent(tp, tn, fp, fn):
    total = tp + tn + fp + fn
    if total <= 0:
        raise ValueError("At least one classified observation is required.")
    return 100.0 * (tp + tn) / total


def sensor_resolution_riu(delta_lambda_min_nm, sensitivity_nm_per_riu):
    if float(sensitivity_nm_per_riu) == 0:
        raise ValueError("Sensitivity cannot be zero.")
    return float(delta_lambda_min_nm) / abs(float(sensitivity_nm_per_riu))


def confinement_loss_db_per_m(wavelength_nm, imag_neff):
    wavelength_m = float(wavelength_nm) * 1e-9
    k0 = 2.0 * math.pi / wavelength_m
    return 8.686 * k0 * abs(float(imag_neff))


def fwhm_from_spectrum(wavelength_nm, response) -> float:
    x = np.asarray(wavelength_nm, dtype=float)
    y = np.asarray(response, dtype=float)
    if x.size != y.size or x.size < 3:
        raise ValueError("Spectrum arrays must have equal length >= 3.")
    peak_i = int(np.argmax(y))
    baseline = float(np.min(y))
    half = baseline + 0.5 * (float(y[peak_i]) - baseline)

    left_candidates = np.where(y[:peak_i] <= half)[0]
    right_candidates = np.where(y[peak_i:] <= half)[0]
    if not len(left_candidates) or not len(right_candidates):
        raise ValueError("Spectrum does not contain both half-maximum crossings.")

    li = left_candidates[-1]
    ri = peak_i + right_candidates[0]
    return float(x[ri] - x[li])


def metrics_from_ri_sweep(df: pd.DataFrame, delta_lambda_min_nm: float):
    rows = []
    for channel, g in df.groupby("channel"):
        g = g.sort_values("analyte_ri")
        sens, r2 = regression_sensitivity(g["analyte_ri"], g["resonance_nm"])
        mean_fwhm = float(g["fwhm_model_nm"].mean())
        rows.append(
            {
                "channel": int(channel),
                "regression_sensitivity_nm_per_riu": sens,
                "linearity_r2": r2,
                "mean_fwhm_nm": mean_fwhm,
                "fom_riu_inv": figure_of_merit(sens, mean_fwhm),
                "spectral_da_nm_inv": spectral_detection_accuracy(mean_fwhm),
                "resolution_riu": sensor_resolution_riu(delta_lambda_min_nm, sens),
            }
        )
    return pd.DataFrame(rows)
