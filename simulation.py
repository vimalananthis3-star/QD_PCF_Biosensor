"""Run RI/channel spectra and export transparent numerical results."""

from __future__ import annotations

import numpy as np
import pandas as pd
import yaml

from fem_solver import ReconstructionSolver


def load_config(path="config.yaml"):
    with open(path, "r", encoding="utf-8") as f:
        return yaml.safe_load(f)


def ri_values(cfg):
    s = cfg["simulation"]
    start = float(s["analyte_ri_min"])
    stop = float(s["analyte_ri_max"])
    step = float(s["analyte_ri_step"])
    count = int(round((stop - start) / step)) + 1
    return np.round(start + np.arange(count) * step, 6)


def wavelength_values(cfg):
    s = cfg["simulation"]
    start = float(s["wavelength_min_nm"])
    stop = float(s["wavelength_max_nm"])
    step = float(s["wavelength_step_nm"])
    count = int(round((stop - start) / step)) + 1
    return start + np.arange(count) * step


def run_ri_sweep(config_path="config.yaml", out_csv="generated_ri_sweep.csv"):
    cfg = load_config(config_path)
    solver = ReconstructionSolver.from_config(config_path)
    wavelengths = wavelength_values(cfg)

    rows = []
    for n in ri_values(cfg):
        for channel in (1, 2):
            loss = solver.spectrum(wavelengths, n, channel=channel)
            i = int(np.argmax(loss))
            rows.append(
                {
                    "analyte_ri": float(n),
                    "channel": channel,
                    "resonance_nm": float(wavelengths[i]),
                    "model_resonance_nm": float(solver.resonance_nm(n, channel)),
                    "fwhm_model_nm": float(solver.fwhm_nm(n, channel)),
                    "peak_loss_arbitrary": float(loss[i]),
                }
            )

    df = pd.DataFrame(rows)
    df.to_csv(out_csv, index=False)
    return df


if __name__ == "__main__":
    df = run_ri_sweep()
    print(df.head().to_string(index=False))
