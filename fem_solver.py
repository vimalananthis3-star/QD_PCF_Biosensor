"""
Portable modal/resonance reconstruction backend.

The manuscript states that the original calculations used COMSOL Multiphysics
FEM. No original .mph model was supplied with the manuscript materials used to
build this package. This module therefore implements a transparent reduced-order
solver and keeps the backend name explicit.

Downstream metric extraction is intentionally separated from this solver so
original exported COMSOL spectra can be substituted without changing metrics.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict

import numpy as np
import yaml

from materials import silica_refractive_index_temperature
from qd_plasmonics import qd_enhancement_factor


@dataclass
class ReconstructionSolver:
    reference_ri: float
    reference_resonance_nm: float
    nominal_sensitivity_nm_per_riu: float
    nonlinear_term_nm_per_riu2: float
    nominal_fwhm_nm: float
    reference_temperature_c: float
    silica_thermo_optic_per_c: float
    qd_factor: float
    channel_asymmetry: float = 0.006

    @classmethod
    def from_config(cls, config_path="config.yaml"):
        with open(config_path, "r", encoding="utf-8") as f:
            cfg = yaml.safe_load(f)
        sim = cfg["simulation"]
        mat = cfg["materials"]
        geo = cfg["geometry"]
        qd_factor = qd_enhancement_factor(
            geo["qd_thickness_nm"],
            geo["qd_diameter_nm"],
            geo["gold_thickness_nm"],
            enabled=True,
        )
        return cls(
            reference_ri=float(sim["reference_ri"]),
            reference_resonance_nm=float(sim["reference_resonance_nm"]),
            nominal_sensitivity_nm_per_riu=float(sim["nominal_sensitivity_nm_per_riu"]),
            nonlinear_term_nm_per_riu2=float(sim["nonlinear_sensitivity_term_nm_per_riu2"]),
            nominal_fwhm_nm=float(sim["nominal_fwhm_nm"]),
            reference_temperature_c=float(mat["reference_temperature_c"]),
            silica_thermo_optic_per_c=float(mat["silica_thermo_optic_per_c"]),
            qd_factor=float(qd_factor),
        )

    def resonance_nm(self, analyte_ri: float, channel: int = 1, temperature_c: float = 25.0):
        dn = float(analyte_ri) - self.reference_ri

        # Keep the nominal sensitivity near the manuscript's Table-5 implied
        # slope, while exposing QD and channel corrections.
        qd_correction = 1.0 + 0.15 * (self.qd_factor - 1.0)
        channel_factor = 1.0 + (self.channel_asymmetry if channel == 1 else -self.channel_asymmetry)

        slope = self.nominal_sensitivity_nm_per_riu * qd_correction * channel_factor
        nonlinear = self.nonlinear_term_nm_per_riu2 * (dn**2)

        # Thermo-optic drift is tied to the silica index change and converted
        # to a small wavelength drift; this is a model parameter, not a claim
        # that the original COMSOL model used the same implementation.
        n_ref = float(
            silica_refractive_index_temperature(
                1000.0,
                self.reference_temperature_c,
                self.reference_temperature_c,
                self.silica_thermo_optic_per_c,
            )
        )
        n_t = float(
            silica_refractive_index_temperature(
                1000.0,
                temperature_c,
                self.reference_temperature_c,
                self.silica_thermo_optic_per_c,
            )
        )
        thermal_shift = 8500.0 * (n_t - n_ref)

        return self.reference_resonance_nm + slope * dn + nonlinear + thermal_shift

    def fwhm_nm(self, analyte_ri: float, channel: int = 1):
        dn = abs(float(analyte_ri) - self.reference_ri)
        ch = 0.4 if channel == 2 else 0.0
        return self.nominal_fwhm_nm + 8.0 * dn + ch

    def effective_index(self, wavelength_nm: float, analyte_ri: float, channel: int = 1):
        """
        Reduced-order complex effective index used to demonstrate confinement
        loss extraction. This is not a full-vector FEM eigenvalue result.
        """
        n_core = float(silica_refractive_index_temperature(wavelength_nm, 25.0))
        overlap = 0.045 + 0.003 * (channel - 1)
        real = n_core * (1.0 - overlap) + analyte_ri * overlap
        resonance = self.resonance_nm(analyte_ri, channel)
        loss_peak = np.exp(-0.5 * ((wavelength_nm - resonance) / (self.fwhm_nm(analyte_ri, channel)/2.355))**2)
        imag = 2.0e-8 + 7.5e-8 * loss_peak
        return complex(real, imag)

    def spectrum(self, wavelengths_nm, analyte_ri: float, channel: int = 1, temperature_c: float = 25.0):
        wavelengths_nm = np.asarray(wavelengths_nm, dtype=float)
        resonance = self.resonance_nm(analyte_ri, channel, temperature_c)
        fwhm = self.fwhm_nm(analyte_ri, channel)
        sigma = fwhm / 2.354820045
        loss = 0.08 + 8.0 * np.exp(-0.5 * ((wavelengths_nm - resonance) / sigma) ** 2)
        return loss

    def metadata(self) -> Dict[str, object]:
        return {
            "backend": "portable_reconstruction",
            "full_vector_fem": False,
            "original_comsol_model_required_for_exact_replication": True,
        }
