# Installation

GWFish Planetary is a separate Python package derived from GWFish. Install it
from a local source checkout:

```bash
python -m pip install .
```

The import name is `GWFish_Planetary`; it does not replace or shadow the
upstream `GWFish` package.

## Optional waveform packages

The built-in `TaylorF2` and `IMRPhenomD` waveforms do not require LALSuite.
Additional LAL frequency-domain approximants are available through the optional
dependency:

```bash
python -m pip install '.[waveforms]'
```

Ephemeris interpolation uses Astropy and `jplephem`, which are installed as
required dependencies. A JPL ephemeris kernel may need to be downloaded by
Astropy on first use.

## Documentation

Install the documentation dependencies, generate the detector pages, and build
the HTML documentation:

```bash
python -m pip install '.[docs]'
python docs/generate_includes.py
python -m sphinx -b html docs/source docs/build/html
```
