"""One-command execution for the flat QD-PCF reproducibility package."""

from __future__ import annotations

import json
import random

import numpy as np
import pandas as pd
import yaml

from geometry import geometry_summary
from simulation import run_ri_sweep
from metrics import metrics_from_ri_sweep
from robustness_analysis import temperature_sweep, crosstalk_analysis
from reproduce_results import reproduce_all
from validate_manuscript import validate


def main(config_path="config.yaml"):
    with open(config_path, "r", encoding="utf-8") as f:
        cfg = yaml.safe_load(f)

    seed = int(cfg["project"]["random_seed"])
    random.seed(seed)
    np.random.seed(seed)

    print("QD-PCF reproducibility package")
    print("=" * 36)
    print(json.dumps(geometry_summary(config_path), indent=2))

    ri_df = run_ri_sweep(config_path)
    delta_lambda = float(cfg["simulation"]["spectrometer_resolution_nm"])
    metric_df = metrics_from_ri_sweep(ri_df, delta_lambda)
    metric_df.to_csv("generated_channel_metrics.csv", index=False)

    temperature_sweep(config_path)
    crosstalk_analysis(config_path)
    reproduce_all()
    report = validate(config_path)

    print("\nGenerated channel metrics:")
    print(metric_df.to_string(index=False))
    print("\nValidation summary:")
    print(
        json.dumps(
            {
                "critical_issue_count": report["critical_issue_count"],
                "warning_count": report["warning_count"],
                "passed_count": report["passed_count"],
            },
            indent=2,
        )
    )
    print("\nCompleted. Review generated_validation_report.json before manuscript resubmission.")


if __name__ == "__main__":
    main()
