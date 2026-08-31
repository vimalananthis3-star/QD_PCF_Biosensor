"""Quantum-dot/plasmonic enhancement model."""

from __future__ import annotations

import math


def qd_enhancement_factor(
    qd_thickness_nm: float,
    qd_diameter_nm: float,
    metal_thickness_nm: float,
    enabled: bool = True,
) -> float:
    """
    Return a bounded multiplicative local-field enhancement proxy.

    This is a reduced-order reconstruction for sensitivity studies. The
    function is deliberately parameterized so QD-on/QD-off ablation is
    reproducible.
    """
    if not enabled:
        return 1.0

    coverage = 1.0 - math.exp(-max(qd_thickness_nm, 0.0) / 8.0)
    size_term = math.exp(-((qd_diameter_nm - 6.0) / 3.0) ** 2)
    metal_match = math.exp(-((metal_thickness_nm - 40.0) / 18.0) ** 2)

    return 1.0 + 0.12 * coverage * size_term * metal_match


def ablation_summary(qd_thickness_nm=10.0, qd_diameter_nm=6.0, metal_thickness_nm=40.0):
    off = qd_enhancement_factor(
        qd_thickness_nm, qd_diameter_nm, metal_thickness_nm, enabled=False
    )
    on = qd_enhancement_factor(
        qd_thickness_nm, qd_diameter_nm, metal_thickness_nm, enabled=True
    )
    return {
        "qd_off_factor": off,
        "qd_on_factor": on,
        "relative_increase_percent": 100.0 * (on / off - 1.0),
    }
