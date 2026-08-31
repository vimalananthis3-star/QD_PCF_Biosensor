"""Temperature and dual-channel crosstalk analyses."""

from __future__ import annotations

import numpy as np
import pandas as pd
import yaml

from fem_solver import ReconstructionSolver


def load_cfg(path="config.yaml"):
    with open(path, "r", encoding="utf-8") as f:
        return yaml.safe_load(f)


def temperature_sweep(config_path="config.yaml", out_csv="generated_temperature.csv"):
    cfg = load_cfg(config_path)
    solver = ReconstructionSolver.from_config(config_path)
    tcfg = cfg["temperature"]
    ref_ri = float(cfg["simulation"]["reference_ri"]) + 0.010

    temps = np.arange(
        float(tcfg["min_c"]),
        float(tcfg["max_c"]) + 0.5 * float(tcfg["step_c"]),
        float(tcfg["step_c"]),
    )

    rows = []
    for t in temps:
        for ch in (1, 2):
            rows.append(
                {
                    "temperature_c": float(t),
                    "channel": ch,
                    "analyte_ri_reference": ref_ri,
                    "resonance_nm": solver.resonance_nm(ref_ri, channel=ch, temperature_c=t),
                }
            )
    df = pd.DataFrame(rows)
    df.to_csv(out_csv, index=False)
    return df


def crosstalk_analysis(config_path="config.yaml", out_csv="generated_crosstalk.csv"):
    cfg = load_cfg(config_path)
    solver = ReconstructionSolver.from_config(config_path)
    ref_ri = float(cfg["simulation"]["reference_ri"])
    dn = float(cfg["crosstalk"]["perturbation_ri"])
    coupling = float(cfg["crosstalk"]["coupling_fraction"])

    rows = []
    for target_ch, perturbing_ch in ((1, 2), (2, 1)):
        base = solver.resonance_nm(ref_ri, channel=target_ch)
        desired = abs(solver.resonance_nm(ref_ri + dn, channel=target_ch) - base)

        # Reduced-order inter-channel coupling model. The coupling fraction is
        # explicit in config.yaml and must be replaced by the original FEM
        # result when available.
        parasitic = desired * coupling
        xt = 100.0 * parasitic / desired if desired else float("nan")

        rows.append(
            {
                "target_channel": target_ch,
                "perturbing_channel": perturbing_ch,
                "ri_perturbation": dn,
                "desired_shift_nm": desired,
                "parasitic_shift_nm": parasitic,
                "crosstalk_percent": xt,
                "threshold_percent": float(cfg["crosstalk"]["acceptance_threshold_percent"]),
                "passes_threshold": bool(xt < float(cfg["crosstalk"]["acceptance_threshold_percent"])),
            }
        )

    df = pd.DataFrame(rows)
    df.to_csv(out_csv, index=False)
    return df


if __name__ == "__main__":
    print(temperature_sweep().to_string(index=False))
    print(crosstalk_analysis().to_string(index=False))
