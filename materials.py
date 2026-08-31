"""Optical-material models used by the QD-PCF reconstruction."""

from __future__ import annotations

import numpy as np


def silica_refractive_index(wavelength_nm):
    """
    Fused-silica Sellmeier equation.

    wavelength_nm may be a scalar or NumPy array.
    Validity is intended for the visible/NIR window used by this package.
    """
    wl_um = np.asarray(wavelength_nm, dtype=float) / 1000.0
    l2 = wl_um**2
    b1, b2, b3 = 0.6961663, 0.4079426, 0.8974794
    c1, c2, c3 = 0.0684043**2, 0.1162414**2, 9.896161**2
    n2 = 1 + b1*l2/(l2-c1) + b2*l2/(l2-c2) + b3*l2/(l2-c3)
    return np.sqrt(n2)


def silica_refractive_index_temperature(
    wavelength_nm,
    temperature_c,
    reference_temperature_c=25.0,
    thermo_optic_per_c=1.1e-5,
):
    n0 = silica_refractive_index(wavelength_nm)
    return n0 + thermo_optic_per_c * (float(temperature_c) - reference_temperature_c)


def metal_permittivity_drude(wavelength_nm, metal="Au"):
    """
    Compact Drude model for qualitative reconstruction.

    It is not a substitute for the exact tabulated/dispersive dataset used in
    the original COMSOL model. Parameters are approximate and are exposed here
    to prevent hidden material assumptions.
    """
    wl = np.asarray(wavelength_nm, dtype=float)
    energy_ev = 1239.841984 / wl

    if metal.lower() in {"au", "gold"}:
        eps_inf, wp, gamma = 9.54, 9.03, 0.071
    elif metal.lower() in {"ag", "silver"}:
        eps_inf, wp, gamma = 3.70, 9.10, 0.018
    else:
        raise ValueError(f"Unsupported metal: {metal}")

    omega = energy_ev
    return eps_inf - (wp**2) / (omega * (omega + 1j * gamma))


def metal_refractive_index(wavelength_nm, metal="Au"):
    return np.sqrt(metal_permittivity_drude(wavelength_nm, metal))


def qd_effective_refractive_index(wavelength_nm, qd_type="CdSe/ZnS"):
    """
    Smooth effective-index approximation for a thin core-shell QD coating.

    The model is intentionally explicit and portable. Original ellipsometric
    data should replace this function when available.
    """
    wl = np.asarray(wavelength_nm, dtype=float)
    base = 2.25 if qd_type.lower().startswith("cdse") else 2.00
    dispersive = 0.10 * np.exp(-((wl - 620.0) / 180.0) ** 2)
    return base + dispersive


def analyte_index_at_temperature(
    n_ref,
    temperature_c,
    reference_temperature_c=25.0,
    thermo_optic_per_c=-1.0e-4,
):
    """Optional biofluid/analyte thermo-optic approximation."""
    return float(n_ref) + thermo_optic_per_c * (
        float(temperature_c) - reference_temperature_c
    )
