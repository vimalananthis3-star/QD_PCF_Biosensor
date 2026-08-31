"""Geometry utilities for the dual-channel QD-PCF reconstruction."""

from __future__ import annotations

from dataclasses import dataclass
from math import cos, sin, pi, sqrt
from typing import Dict, List, Tuple

import yaml


@dataclass(frozen=True)
class Geometry:
    pitch_um: float
    air_hole_diameter_um: float
    core_diameter_um: float
    sensing_channel_diameter_um: float
    lattice_rings: int
    gold_thickness_nm: float
    silver_thickness_nm: float
    qd_thickness_nm: float
    pml_thickness_um: float
    fiber_length_mm: float


def load_geometry(config_path: str = "config.yaml") -> Geometry:
    with open(config_path, "r", encoding="utf-8") as f:
        cfg = yaml.safe_load(f)["geometry"]
    return Geometry(
        pitch_um=float(cfg["pitch_um"]),
        air_hole_diameter_um=float(cfg["air_hole_diameter_um"]),
        core_diameter_um=float(cfg["core_diameter_um"]),
        sensing_channel_diameter_um=float(cfg["sensing_channel_diameter_um"]),
        lattice_rings=int(cfg["lattice_rings"]),
        gold_thickness_nm=float(cfg["gold_thickness_nm"]),
        silver_thickness_nm=float(cfg["silver_thickness_nm"]),
        qd_thickness_nm=float(cfg["qd_thickness_nm"]),
        pml_thickness_um=float(cfg["pml_thickness_um"]),
        fiber_length_mm=float(cfg["fiber_length_mm"]),
    )


def hex_lattice_centers(pitch_um: float, rings: int) -> List[Tuple[float, float]]:
    """
    Generate axial-coordinate centers for a finite hexagonal lattice.

    The central coordinate is omitted because it represents the PCF core.
    """
    pts: List[Tuple[float, float]] = []
    for q in range(-rings, rings + 1):
        r1 = max(-rings, -q - rings)
        r2 = min(rings, -q + rings)
        for r in range(r1, r2 + 1):
            if q == 0 and r == 0:
                continue
            x = pitch_um * sqrt(3.0) * (q + r / 2.0)
            y = pitch_um * 1.5 * r
            pts.append((x, y))
    return pts


def sensing_channel_centers(g: Geometry) -> Dict[str, Tuple[float, float]]:
    """
    Place two symmetric sensing channels adjacent to the core.
    """
    offset = sqrt(3.0) * g.pitch_um
    return {"channel_1": (-offset, 0.0), "channel_2": (offset, 0.0)}


def geometry_summary(config_path: str = "config.yaml") -> dict:
    g = load_geometry(config_path)
    lattice = hex_lattice_centers(g.pitch_um, g.lattice_rings)
    channels = sensing_channel_centers(g)
    return {
        "pitch_um": g.pitch_um,
        "air_hole_diameter_um": g.air_hole_diameter_um,
        "core_diameter_um": g.core_diameter_um,
        "sensing_channel_diameter_um": g.sensing_channel_diameter_um,
        "gold_thickness_nm": g.gold_thickness_nm,
        "silver_thickness_nm": g.silver_thickness_nm,
        "qd_thickness_nm": g.qd_thickness_nm,
        "pml_thickness_um": g.pml_thickness_um,
        "fiber_length_mm": g.fiber_length_mm,
        "lattice_air_hole_count": len(lattice),
        "channel_centers_um": channels,
    }


if __name__ == "__main__":
    import json
    print(json.dumps(geometry_summary(), indent=2))
