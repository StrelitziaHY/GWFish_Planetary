# GWFish Planetary

[中文说明](README_zh.md) · [Documentation](https://gwfish.readthedocs.io/) · [Upstream GWFish](https://github.com/janosch314/GWFish)

GWFish Planetary is a research package for gravitational-wave signal-to-noise
ratio (SNR), detection-horizon, and Fisher-matrix calculations. It extends
[GWFish](https://github.com/janosch314/GWFish) with configurable seismometer
arrays on solid planetary bodies while retaining the upstream terrestrial,
lunar, and space-detector interfaces.

The independent import name is **`GWFish_Planetary`**. Installing this package
does not replace or shadow an upstream `GWFish` installation.

> **Research scope:** the Io and Dione configurations use their host-planet
> system barycenters as position proxies. They are suitable for exploratory SNR
> studies, but coherent sky localization with these configurations is
> approximate. See [Orbits and rotation](#orbits-and-rotation).

## Features

- Upstream Earth-based detectors, LISA, and the original `lunararray` model.
- A generic `bodyarray` detector class supporting any registered solid body and
  arbitrary combinations in one `Network`.
- Custom displacement-noise instruments and tabulated solid-body responses.
- One-sided equivalent strain PSDs with the horizontal response convention
  \(2T(f)\), station averaging, and optional terrain amplification.
- Constant or frequency-dependent terrain amplification defined in YAML.
- Fixed-pole body rotation and interpolated Astropy/JPL barycentric positions.
- Built-in `TaylorF2` and `IMRPhenomD` waveforms, plus optional LALSuite
  frequency-domain waveforms.
- Network SNR, detector and network Fisher matrices, horizon calculations, and
  sky-localization ellipse areas.

## Installation

Python 3.9 or newer is required. From the repository root:

```bash
python -m pip install .
```

To enable additional LALSuite waveforms:

```bash
python -m pip install '.[waveforms]'
```

The built-in `TaylorF2` and `IMRPhenomD` paths do not require LALSuite. Astropy
may download a JPL ephemeris kernel on first use.

To build the documentation:

```bash
python -m pip install '.[docs]'
python docs/generate_includes.py
python -m sphinx -b html docs/source docs/build/html
```

## Quick start

```python
import numpy as np
import pandas as pd

import GWFish_Planetary.modules as gw

parameters = pd.DataFrame({
    'chirp_mass': [26.1],             # detector-frame solar masses
    'mass_ratio': [0.83],
    'luminosity_distance': [1000.0], # Mpc
    'theta_jn': [0.0],
    'ra': [1.0],                     # radians
    'dec': [0.2],                    # radians
    'psi': [0.3],
    'phase': [0.0],
    'geocent_time': [1261872000.0],  # GPS seconds
    'a_1': [0.0],
    'a_2': [0.0],
})

network = gw.detection.Network(
    ['Moon_TX', 'Dione_TX'], detection_SNR=(0.0, 8.0))

fisher_parameters = ['chirp_mass', 'ra', 'dec', 'psi']
detected, network_snr, errors, sky_area = gw.fishermatrix.compute_network_errors(
    network=network,
    parameter_values=parameters,
    fisher_parameters=fisher_parameters,
    waveform_model='IMRPhenomD',
    waveform_class=gw.waveforms.IMRPhenomD,
)

print(network_snr)
print(dict(zip(fisher_parameters, errors[0])))
```

`sky_area` is the one-sigma ellipse area in steradians. For a 90% area in square
degrees:

```python
sky_area_90 = sky_area * gw.fishermatrix.sky_localization_percentile_factor(90.0)
```

For a single detector:

```python
detector = gw.detection.Detector('Moon_TX')
fisher, snr_squared = gw.fishermatrix.compute_detector_fisher(
    detector,
    parameters.iloc[0],
    fisher_parameters=fisher_parameters,
    waveform_model='IMRPhenomD',
    waveform_class=gw.waveforms.IMRPhenomD,
)
```

The Fisher routines differentiate with respect to detector-frame `chirp_mass`.
A source-frame result requires the appropriate redshift Jacobian; it is not
silently applied by these routines.

## Detector configuration

`GWFish_Planetary/detectors.yaml` contains named detector instances. The public
constructors remain close to upstream GWFish:

```python
from pathlib import Path
from GWFish_Planetary.modules.detection import Detector, Network

config = Path('my_detectors.yaml')
detector = Detector('MyArray', config=config)
network = Network(['Moon_TX', 'MyArray'], config=config)
```

Supported classes are:

| `detector_class` | Location and response model |
|---|---|
| `earthL`, `earthDelta` | Upstream terrestrial interferometers |
| `satellitesolarorbit` | Upstream solar-orbit interferometer model |
| `lunararray` | Original GWFish lunar-array response and tabulated strain PSD |
| `bodyarray` | Solid-body horizontal response, custom displacement noise, rotation, and ephemeris |

A `bodyarray` example:

```yaml
Dione_TX_custom:
  body: dione
  instrument: tx
  n_stations: 4
  terrain_factor_profile: log_ramp_10mHz_100mHz_1_to_10
  lat: 0
  lon: 0
  azimuth: null
  duty_factor: 1
  detector_class: bodyarray
  mission_lifetime: 10 * 3.16e7
  rotation_epoch: 1261872000.0
  rotation_phase: 0.0
  plotrange: 0.03, 0.5, 1e-24, 1e-16
  fmin: 0.03
  fmax: 0.5
  spacing: linear
  df: 5e-5
```

`azimuth: null` creates two orthogonal horizontal components. A numeric azimuth
creates one component. `spacing: linear` requires `df`; `spacing: geometric`
requires `npoints`. `utilities.add_new_detector` validates these fields and can
append a new named entry to a YAML configuration.

## Solid-body response and noise convention

For one horizontal channel, the measurement model is

\[
d(t)=2T(f)\,(\hat r\cdot\mathsf h\cdot\hat e)\,h(t)+x_n(t).
\]

The code folds the deterministic amplitude response into an equivalent strain
PSD:

\[
S_h(f)=\frac{x_n(f)^2}{[2T(f)]^2N F(f)^2},
\qquad h_n(f)=\sqrt{fS_h(f)}.
\]

- \(T(f)\) is the tabulated horizontal Dyson response amplitude in m/strain.
- The factor 2 is part of the horizontal-channel convention and is independent
  of the number of stations.
- \(x_n(f)\) is the single-instrument displacement ASD in m/\(\sqrt{\mathrm{Hz}}\).
- \(N\) is `n_stations`, assuming identical independent instruments.
- \(F(f)\) is the assumed signal terrain amplification. Set it to 1 to disable
  this assumption.
- Outside the registered response interval, the PSD is infinite.
- Network SNR squares and Fisher matrices are summed over independent detectors;
  no body-specific Fisher branch is required.

### Custom instrument noise

`modules/bodynoise.py` provides three instrument names:

| Name | Model |
|---|---|
| `tx` | Analytic thermal and interferometric readout acceleration noise, converted to displacement ASD |
| `lgwa_si` | Log-log interpolation of digitized single-sensor displacement-ASD anchors |
| `lgwa_nb` | Corresponding digitized LGWA-Nb anchors |

To add an instrument, add a case to `instrument_displacement_asd(instrument, f)`
returning a single-sensor displacement ASD in m/\(\sqrt{\mathrm{Hz}}\), then use
that name as `instrument` in the detector YAML. Noise anchors outside their
tabulated frequency range use endpoint extrapolation in log-log space; the
response validity interval ultimately controls the usable band.

### Registering a new body

1. Put the response table in `GWFish_Planetary/body_data/`.
2. Add an entry to `body_data/bodies.yaml`:

   ```yaml
   my_body:
     response_file: my_body_response.txt
     response_skiprows: 3
     horizontal_response_column: 1  # zero-based NumPy column index
     valid_range_hz: [0.001, 0.5]
     ephemeris_target: my_body
     ephemeris_position_proxy: false
     ephemeris_time_step_seconds: 3600.0
     rotation_pole_ra_deg: 0.0
     rotation_pole_dec_deg: 90.0
     rotation_period_days: 1.0
   ```

3. Add one or more `bodyarray` entries to a detector YAML.

The response loader uses the absolute value of the selected column and linearly
interpolates \(\log T\) against \(\log f\). Frequencies and amplitudes must be
finite and positive, and frequencies must be strictly increasing. No new
projection, SNR, or Fisher class is needed.

## Frequency-dependent terrain amplification

All named profiles are centralized in `body_data/terrain_profiles.yaml`:

```yaml
profiles:
  constant_10:
    interpolation: linear_in_log10_frequency
    frequency_hz: [0.01]
    factor: [10.0]
  log_ramp_10mHz_100mHz_1_to_10:
    interpolation: linear_in_log10_frequency
    frequency_hz: [0.01, 0.1]
    factor: [1.0, 10.0]
```

Select a profile in a `bodyarray` entry:

```yaml
terrain_factor_profile: log_ramp_10mHz_100mHz_1_to_10
```

The interpolation is **linear in \(F\) versus \(\log_{10}f\)**, not linear in
\(\log F\). Values outside the knots are held at the endpoint values. The example
therefore gives \(F=1\) below 10 mHz, \(F=5.5\) at the logarithmic midpoint, and
\(F=10\) above 100 mHz. A profile takes precedence over the scalar
`terrain_factor`. Omitting the profile retains the scalar path; `terrain_factor:
10.0` and `constant_10` reproduce the same equivalent PSD.

This setting affects only the `bodyarray` entries where it is explicitly
selected. Original `lunararray` detectors and LISA are unchanged.

## Orbits and rotation

`BodyEphemeris` evaluates `astropy.coordinates.get_body_barycentric` with the
JPL ephemeris and linearly interpolates Cartesian positions in GPS time. The
default Moon path instead uses `MoonEphemeris`, with cubic interpolation on a
one-hour grid. Original `lunararray` detectors use `LunarStationEphemeris`:
their local vertical/north/east frame and station position include the Moon's
actual orientation and librations from the supplied 2005--2055 frame data.
LISA uses `SolarOrbitEphemeris`, which follows the Earth's actual orbit in ICRS,
trails it by 20 degrees, and includes the barycentric light-travel delay.
`IoEphemeris` is a project-specific convenience wrapper using Jupiter as an
approximate Io position.

For station orientation, the model uses a fixed rotation pole and

\[
W(t)=W_0+\frac{2\pi(t-t_{\rm ref})}{P},
\]

where `rotation_phase` is \(W_0\), `rotation_epoch` is \(t_{\rm ref}\), and \(P\)
comes from `rotation_period_days`. The epoch and phase remain fixed during time
slicing and Fisher differentiation. This is not a full IAU precession, nutation,
or physical-libration model.

**Important:** the default Io and Dione ephemeris targets are `jupiter` and
`saturn`, respectively. Their `ephemeris_position_proxy: true` flags produce a
runtime warning. The omitted satellite orbit around the host introduces a phase
error whose magnitude is frequency dependent; a pure phase factor does not
change single-detector SNR, but it can change coherent multi-detector Fisher
localization. These results must not be presented as precision satellite-orbit
calculations. A precision implementation should query geometric satellite states
relative to the Solar System barycenter in a consistent J2000/ICRF frame, with no
aberration correction, and choose an interpolation step suitable for the actual
satellite motion.

## Fisher matrices and horizons

The package retains the upstream SVD-based `invertSVD` algorithm and local
Gaussian Fisher approximation. Finite differences are used except for the
analytic distance and coalescence-time derivatives. Waveforms and time
derivatives follow LAL's Fourier convention; the merger-phase derivative is
evaluated by finite differences. The default `redefine_tf_vectors=False` keeps
the detector grids. Setting it to `True` is currently disabled and raises
`NotImplementedError`; the option is retained only for upstream API
compatibility.

The horizon interface supports either a `Detector` or a `Network`:

```python
distance_mpc, redshift = gw.horizon.horizon(
    {
        'mass_1': 30.0,
        'mass_2': 30.0,
        'theta_jn': 0.0,
        'ra': 1.0,
        'dec': 0.2,
        'psi': 0.0,
        'phase': 0.0,
        'geocent_time': 1261872000.0,
        'a_1': 0.0,
        'a_2': 0.0,
    },
    network,
    target_SNR=8.0,
    waveform_model='IMRPhenomD',
    waveform_class=gw.waveforms.IMRPhenomD,
    source_frame_masses=True,
)
```

Fisher errors are unreliable for low-SNR or ill-conditioned sources. A formal
sky ellipse larger than the whole sky is a sign that the local approximation is
not meaningful; the package does not clip it to a physical area.

The separate workspace Fisher study in `calc_Dione_F/fisher_horizon.py` uses a
four-parameter full-matrix inversion and converts the chirp-mass covariance to
the source frame with its redshift Jacobian. That study-specific choice is not a
new default in `compute_network_errors`.

## Differences from upstream GWFish

The package was derived from upstream commit
`5a19d3bf458b8e56aeee619484bff9d0204fcbee` and synchronized through upstream
commit `8d91053da1c0c1cf1ca68bf9572b770e826a7211` (2026-12-16).
The main intentional changes relative to that synchronized upstream state are:

| Area | Change |
|---|---|
| Package identity | Renamed to `GWFish_Planetary`; imports are independent of upstream `GWFish`; metadata and version are unified at 1.0.0. |
| Planetary arrays | Added `bodyarray`, body registry, response loading, instrument noise, generic station geometry, fixed-epoch rotation, and `BodyEphemeris`. |
| Response normalization | Custom solid-body channels consistently use \(2T\); the original `lunararray` path remains separate. |
| Terrain amplification | Added validated scalar and named frequency-dependent profiles; default included custom arrays retain scalar \(F=10\). |
| Orbit diagnostics | Added explicit host-barycenter proxy metadata and runtime warnings for Io and Dione. |
| Waveforms | The built-in IMRPhenomD phase derivative is evaluated against geometric frequency, with endpoint clamping outside the interpolation grid. Fixed `delta_t` initialization, non-integer TaylorF2 `maxn` validation, and the IMRPhenomD plotting helper. |
| Projection and horizons | Disabled the inconsistent upstream time-frequency regridding path with an explicit `NotImplementedError`; the default fixed-grid path is unchanged. Empty in-band slices now preserve the component dimension. |
| Network Fisher | `compute_network_errors` consistently returns `(detected, network_snr, parameter_errors, sky_localization)`; it no longer mutates the caller's parameter list and forwards `redefine_tf_vectors`. Empty inputs raise `ValueError`; failed inversions preserve SNR and return `NaN` errors instead of causing secondary indexing errors. The inversion algorithm itself is unchanged. |
| Auxiliary and text output | Fixed mass-pair conversion in the legacy auxiliary horizon helpers and the ET component lookup. Fisher text export now filters excluded parameters consistently and writes string event identifiers without applying numeric formatting to them. |
| Utilities | `get_detector_psd` obtains PSD data through `Detector`, including dynamic body-array PSDs. `add_new_detector` validates class-specific requirements and writes the correct `plotrange` key. |
| Detection reporting | `analyzeDetections` now requires explicit per-event detector SNR arrays rather than nonexistent `Network.SNR` attributes, and returns the augmented DataFrame. |
| Configuration safety | YAML reading uses `safe_load`; numerical configuration expressions retain the upstream expression syntax. |
| CBC example | Updated the current `Network` and SNR call signatures, plot-range access, population-file argument, and output directory handling. |
| Detector catalog | Synchronized the CE20/CE40 and ET PSD updates, KAGRA/LGWA naming, LISA orbital offset, and removal of obsolete catalog entries. Legacy unreferenced PSD files are retained for workspace compatibility. |
| Documentation | Detector generation supports dynamic body-array PSDs; documentation metadata, installation, and Read the Docs generation steps were updated. |

The December 2026 upstream synchronization also added the zero-noise likelihood
and Bilby adapter, LAL-consistent waveform/time-derivative signs, finite-difference
merger-phase derivatives, accurate LISA and LGWA geometry, the LISA arm-response
and T-channel-noise corrections, cubic Moon interpolation, and updated terrestrial
PSDs. The final synchronized revision makes the 15 km L-shaped ET geometry the
default; it does not alter the planetary-array, LGWA, or LISA calculations.
These are upstream changes, not new planetary-array conventions.

## Scientific limitations and data quality

- Fisher matrices describe a local Gaussian approximation, generally at
  sufficiently high SNR. Check conditioning and derivatives for each use case.
- Response tables and design noise curves are model inputs, not universal
  predictions. Structural-model uncertainty can dominate numerical error.
- The LGWA instrument anchors in `bodynoise.py` are digitized approximants; they
  are distinct from the original tabulated `lunararray` strain PSDs.
- Dione uses a spherical-average, fully solid, no-global-ocean Pratt reference
  branch, not a unique interior inversion. The horizontal response is column 2
  (zero-based) of the seven-column table and covers 0.001–0.5 Hz.
- `dione_validation.txt` and `dione_quality_control.json` intentionally retain
  `strict_guide_identity_pass: false` and `strict_guide_response_pass: false`.
  The 1–20 mHz response has an approximately 3.5% numerical systematic offset;
  direct Dyson integrals were not replaced by identity-substituted values.
  Physical and structural uncertainties are larger.
- Default Io and Dione positions omit motion around their host planets, as
  detailed above.
- A fixed relative response phase is assumed; no additional phase calibration or
  stochastic terrain-response model is included.
- Ephemeris interpolation grids are cached from the first query range. Complete
  workflows should be run in their documented order from a fresh process when
  exact reproduction of archived matrices is required; isolated evaluations with
  a different cache history can differ slightly through interpolation.

## Workspace reproduction

The accompanying research workspace keeps scientific workflows outside the
installable package. From the workspace root:

```bash
python calc_Dione_F/plot_strain_curves.py
python calc_Dione_F/horizon.py --workers 9
python calc_Dione_F/fisher_horizon.py
```

These commands regenerate the strain, horizon, Fisher, corner-plot, and
sky-localization products in `calc_Dione_F/results/`. The earlier constant-
\(F=10\) Dione products remain in `calc_Dione/results/`. Archived Moon–Io results
using the old \(T\) normalization are not interchangeable with current \(2T\)
results.

**Archive compatibility:** `calc_Dione_F` and `calc_localization_time` were
recomputed and validated after the 2026-12-13 upstream synchronization. Other
older workspace archives may still predate these corrections. The
Fourier-convention, LISA, LGWA, and Moon-interpolation corrections can change
regenerated numerical results; compare older outputs explicitly before treating
regenerated output as a replacement.

## Citation and license

Please cite the original GWFish publication when using the upstream framework:

```bibtex
@ARTICLE{DupletsaHarms2023,
  author = {Dupletsa, U. and Harms, J. and Banerjee, B. and Branchesi, M. and
            Goncharov, B. and Maselli, A. and Oliveira, A. C. S. and
            Ronchini, S. and Tissino, J.},
  title = {GWFISH: A simulation software to evaluate parameter-estimation
           capabilities of gravitational-wave detector networks},
  journal = {Astronomy and Computing},
  year = {2023},
  volume = {42},
  pages = {100671},
  doi = {10.1016/j.ascom.2022.100671},
  eprint = {2205.02499},
  archivePrefix = {arXiv}
}
```

This work is distributed under the
[Creative Commons Attribution 4.0 International License](https://creativecommons.org/licenses/by/4.0/).
See `LICENSE`. Retain the upstream attribution and cite the sources of any
sensitivity or response data used in a publication.
