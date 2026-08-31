"""Automated numerical and traceability checks for the manuscript."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from metrics import interval_sensitivities, figure_of_merit, spectral_detection_accuracy


MANUSCRIPT_TABLE5 = pd.DataFrame(
    {
        "ri": [1.330, 1.340, 1.350, 1.360, 1.370],
        "resonance_nm": [875.0, 987.0, 1103.0, 1218.0, 1334.0],
        "reported_sensitivity": [11900.0, 12050.0, 12200.0, 12250.0, 12400.0],
    }
)


def rel_error_percent(a, b):
    if float(b) == 0:
        return float("inf")
    return 100.0 * abs(float(a) - float(b)) / abs(float(b))


def validate(config_path="config.yaml"):
    with open(config_path, "r", encoding="utf-8") as f:
        cfg = yaml.safe_load(f)

    issues = []
    warnings = []
    passed = []

    # 1) Table-5 interval sensitivities.
    implied = interval_sensitivities(
        MANUSCRIPT_TABLE5["ri"], MANUSCRIPT_TABLE5["resonance_nm"]
    )
    tol = float(cfg["validation"]["sensitivity_relative_tolerance_percent"])
    for i, s in enumerate(implied):
        reported = float(MANUSCRIPT_TABLE5.iloc[i]["reported_sensitivity"])
        err = rel_error_percent(reported, s)
        if err > tol:
            issues.append(
                {
                    "check": "table5_sensitivity_consistency",
                    "interval": f"{MANUSCRIPT_TABLE5.iloc[i]['ri']:.3f}-{MANUSCRIPT_TABLE5.iloc[i+1]['ri']:.3f}",
                    "implied_nm_per_riu": float(s),
                    "reported_nm_per_riu": reported,
                    "relative_error_percent": err,
                }
            )

    # 2) Spectral range.
    wl_max = float(cfg["simulation"]["wavelength_max_nm"])
    wl_min = float(cfg["simulation"]["wavelength_min_nm"])
    for wl in MANUSCRIPT_TABLE5["resonance_nm"]:
        if wl < wl_min or wl > wl_max:
            issues.append(
                {
                    "check": "wavelength_inside_configured_range",
                    "resonance_nm": float(wl),
                    "configured_min_nm": wl_min,
                    "configured_max_nm": wl_max,
                }
            )
    if not any(x["check"] == "wavelength_inside_configured_range" for x in issues):
        passed.append("All manuscript Table-5 resonance wavelengths lie inside the configured reconstruction range.")

    # 3) Spectral DA is dimensional, not percentage.
    biom = pd.read_csv("biomarker_cases.csv")
    for _, row in biom.iterrows():
        da = spectral_detection_accuracy(row["reported_fwhm_nm"])
        if row["reported_accuracy_percent"] > 1.0:
            warnings.append(
                {
                    "check": "detection_accuracy_definition",
                    "biomarker": row["biomarker"],
                    "one_over_fwhm_nm_inv": da,
                    "reported_percentage": float(row["reported_accuracy_percent"]),
                    "message": "1/FWHM cannot generate the reported percentage; classification validation data are required for a percentage accuracy.",
                }
            )

    # 4) Resolution requires declared delta lambda.
    delta = cfg["simulation"].get("spectrometer_resolution_nm", None)
    if delta is None:
        issues.append(
            {
                "check": "resolution_delta_lambda_declared",
                "message": "spectrometer_resolution_nm is missing.",
            }
        )
    else:
        passed.append(f"Resolution uses explicit delta_lambda_min = {float(delta):.4f} nm.")

    # 5) Benchmark traceability.
    bench = pd.read_csv("benchmark_sources.csv")
    unsupported = bench[bench["verification_status"].str.contains("unsupported", na=False)]
    if len(unsupported):
        warnings.append(
            {
                "check": "benchmark_traceability",
                "unsupported_rows": unsupported["source_id"].tolist(),
                "message": "Unsupported benchmark rows must not be used as literature evidence until exact original sources are supplied.",
            }
        )

    # 6) Crosstalk requires generated calculation.
    cpath = Path("generated_crosstalk.csv")
    if cpath.exists():
        cdf = pd.read_csv(cpath)
        threshold = float(cfg["crosstalk"]["acceptance_threshold_percent"])
        if bool((cdf["crosstalk_percent"] < threshold).all()):
            passed.append(
                f"Portable reconstruction crosstalk is below configured threshold {threshold:.3f}%."
            )
        else:
            warnings.append(
                {
                    "check": "crosstalk_threshold",
                    "message": "At least one channel exceeds configured crosstalk threshold.",
                }
            )
    else:
        warnings.append(
            {
                "check": "crosstalk_generated",
                "message": "Run robustness_analysis.py or run_all.py before making a crosstalk claim.",
            }
        )

    # 7) Explicitly state the backend limitation.
    if cfg["simulation"]["backend"] == "portable_reconstruction":
        warnings.append(
            {
                "check": "exact_comsol_replication",
                "message": "The repository contains a transparent reconstruction backend. Exact replication of the manuscript's claimed COMSOL FEM requires the original .mph model or raw exported FEM spectra.",
            }
        )

    report = {
        "critical_issue_count": len(issues),
        "warning_count": len(warnings),
        "passed_count": len(passed),
        "critical_issues": issues,
        "warnings": warnings,
        "passed": passed,
    }

    with open("generated_validation_report.json", "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)

    return report


if __name__ == "__main__":
    report = validate()
    print(json.dumps(report, indent=2))
    # Non-zero status is reserved for problems in the configured reproducibility
    # package itself. Manuscript-data inconsistencies are reported rather than
    # preventing generation of the audit artifact.
