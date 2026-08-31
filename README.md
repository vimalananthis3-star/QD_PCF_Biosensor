# QD–PCF Multi-Biomarker Biosensor Reproducibility Package

This flat repository provides an auditable computational reconstruction of the manuscript-described **quantum-dot-enhanced dual-channel plasmonic photonic-crystal-fiber (QD–PCF) biosensor**.

## Scientific scope

The manuscript describes a dual-channel PCF sensor with:

- hexagonal cladding air-hole lattice,
- two sensing channels,
- fused-silica background,
- Au and Ag plasmonic layers,
- a CdSe/ZnS quantum-dot layer,
- refractive-index interrogation,
- temperature analysis,
- channel-crosstalk analysis,
- wavelength sensitivity, FWHM, figure of merit, spectral detection accuracy, resolution, and confinement-loss calculations.

The manuscript states that COMSOL Multiphysics FEM was used. The original `.mph` model and raw COMSOL field/spectrum exports were not supplied with the manuscript files used to construct this repository. Therefore, this package **does not pretend to be the undisclosed original COMSOL project**. Instead, it provides:

1. a transparent reconstruction of the stated geometry and material models;
2. a portable reduced-order resonance solver for reproducibility checks;
3. explicit equations for every reported performance metric;
4. a manuscript-consistency validator;
5. an import path for original COMSOL/exported spectra when such data are available.

For exact replication of the originally reported finite-element field solutions, the original COMSOL model or exported raw spectral data should be deposited together with this repository.

## Flat repository

No folders are required. The repository consists only of root-level files:

- `README.md`
- `requirements.txt`
- `config.yaml`
- `run_all.py`
- `geometry.py`
- `materials.py`
- `fem_solver.py`
- `qd_plasmonics.py`
- `simulation.py`
- `metrics.py`
- `robustness_analysis.py`
- `biomarker_cases.csv`
- `benchmark_sources.csv`
- `references.bib`
- `reproduce_results.py`
- `validate_manuscript.py`
- `CODE_AVAILABILITY.md`

## Reproducibility design

`config.yaml` is the single source of truth. Geometry, spectral range, refractive-index sweep, temperature range, layer thicknesses, mesh/convergence targets, and spectrometer resolution are never duplicated across scripts.

The complete workflow is:

```text
config.yaml
    |
geometry.py + materials.py
    |
qd_plasmonics.py
    |
fem_solver.py
    |
simulation.py
    |
metrics.py
    |
robustness_analysis.py
    |
reproduce_results.py
    |
validate_manuscript.py
```

## Installation

Python 3.10 or later is recommended.

```bash
python -m venv .venv
```

Linux/macOS:

```bash
source .venv/bin/activate
```

Windows:

```powershell
.venv\Scripts\activate
```

Install dependencies:

```bash
pip install -r requirements.txt
```

## One-command execution

```bash
python run_all.py
```

Expected generated root-level outputs include:

```text
generated_ri_sweep.csv
generated_biomarker_metrics.csv
generated_temperature.csv
generated_crosstalk.csv
generated_table5_corrected.csv
generated_validation_report.json
generated_ri_sweep.png
generated_temperature.png
generated_crosstalk.png
```

## Metric definitions

### Wavelength sensitivity

```text
S_lambda = Delta(lambda_res) / Delta(n)
```

Unit: nm/RIU.

For tabulated RI sweeps, the repository reports both interval sensitivity and a global linear-regression sensitivity. This prevents the common error of assigning a sensitivity value that is inconsistent with adjacent resonance wavelengths.

### Figure of merit

```text
FOM = S_lambda / FWHM
```

Unit: RIU^-1.

### Spectral detection accuracy

Many SPR papers define a *spectral* detection-accuracy quantity as:

```text
DA_spectral = 1 / FWHM
```

Unit: nm^-1.

This is **not a percentage** and is kept separate from clinical/classification accuracy.

### Classification accuracy

A percentage accuracy is computed only when TP, TN, FP, and FN are genuinely available:

```text
Accuracy_percent =
100 * (TP + TN) / (TP + TN + FP + FN)
```

This repository intentionally does not invent TP/TN/FP/FN observations.

### Refractive-index resolution

```text
R = delta_lambda_min / S_lambda
```

Unit: RIU.

`delta_lambda_min` is explicitly declared in `config.yaml`; it is never hidden.

### Confinement loss

When a complex effective modal index is available:

```text
CL = 8.686 * (2*pi/lambda) * Im(n_eff) * 10^6
```

for wavelength in metres, reported as dB/m.

The portable reconstruction backend uses an explicit reduced-order loss model. If original complex-mode data are supplied, the exact equation above should be used directly.

## Crosstalk definition

Channel crosstalk is not stated as an unsupported percentage. It is calculated by perturbing one channel while the other is fixed:

```text
XT_1<-2 (%) =
100 * |Delta lambda_1 caused by channel-2 perturbation|
      / |Delta lambda_1 caused by channel-1 target perturbation|
```

and analogously for `XT_2<-1`.

A `< 2%` claim is permitted only when the numerical result satisfies the threshold configured in `config.yaml`.

## Temperature model

The thermo-optic relation is:

```text
n(T) = n(T0) + (dn/dT) * (T - T0)
```

The configured fused-silica thermo-optic coefficient is treated as a model input and is reported in every generated result.

## Manuscript consistency checks

`validate_manuscript.py` checks the numerical issues that can otherwise survive manual revision:

- Table-5 finite-difference sensitivities are recomputed from the listed wavelengths and RI values.
- Resonance wavelengths are checked against the declared spectral simulation interval.
- FOM is recomputed from sensitivity/FWHM.
- `1/FWHM` is prevented from being reported as a percentage.
- `delta_lambda_min` is explicitly required for resolution.
- crosstalk requires a definition and a computed value.
- benchmark rows must include exact title, DOI, sensor description, metric and verification status.

The validator exits non-zero when critical consistency errors remain.

## Original COMSOL/raw-data import

If the original study exported resonance spectra as CSV, the portable solver can be bypassed without changing the downstream analysis. A CSV can contain:

```text
wavelength_nm,loss_db_m,channel,analyte_ri,temperature_c
```

The metric functions in `metrics.py` can then process the original numerical spectra.

## Benchmark traceability

`benchmark_sources.csv` deliberately avoids unsupported substitutions. Rows contain an exact DOI/title and state whether a performance value was verified from the source.

Two useful, traceable PCF-SPR examples are included:

- Araf Shafkat, *Analysis of a gold coated plasmonic sensor based on a duplex core photonic crystal fiber*, Sensing and Bio-Sensing Research 28 (2020) 100324, DOI `10.1016/j.sbsr.2020.100324`, maximum wavelength sensitivity 10,700 nm/RIU.
- A. K. Shakya et al., *Design of an ultra-sensitive bimetallic anisotropic PCF SPR biosensor for liquid analytes sensing*, Optics Express 30(6) (2022) 9233–9255, DOI `10.1364/OE.432263`, maximum wavelength sensitivity 20,000 nm/RIU for x polarization and reported FOM 93.45 RIU^-1.

A graphene–MoS2 tapered-fiber DNA hybridization paper is listed with corrected bibliographic identity and DOI `10.1109/TPS.2022.3211645`; numerical values are not fabricated where full verification is unavailable.

## Scientific-use note

The repository is intended to strengthen reproducibility and expose inconsistencies before resubmission. Generated values should replace manuscript values only after the authors confirm that the chosen model corresponds to the actual simulation/model used in the study.

## DOI archiving

The manuscript is under review, so no DOI is inserted here. After the final code and original simulation artifacts have been checked, the release can be archived in a DOI-assigning repository such as Zenodo. The resulting DOI can then be added to the manuscript's Code Availability section.
