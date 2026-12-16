# GWFish Planetary

GWFish Planetary estimates gravitational-wave signal-to-noise ratios and Fisher
matrix parameter errors for networks of present and future detectors. It extends
[GWFish](https://github.com/janosch314/GWFish) with configurable seismometer
arrays on the Moon, Io, Dione, and additional registered solid bodies.

The package retains the upstream `Detector`, `Network`, projection, SNR, horizon,
and Fisher interfaces while adding solid-body response functions, instrument
noise models, frequency-dependent terrain amplification, body rotation, and
ephemeris-based motion. The English and Chinese project guides in `README.md`
and `README_zh.md` describe these extensions and their scientific limitations.

```{seealso}
For the Fisher formalism and the original terrestrial and space detector
implementations, see the
[GWFish paper](https://www.sciencedirect.com/science/article/abs/pii/S2213133722000853).
```

```{toctree}
:glob:
:maxdepth: 1
:titlesonly:
:caption: Introduction

installation.md
glossary.md
```

```{toctree}
:glob:
:maxdepth: 1
:titlesonly:
:caption: Tutorials

tutorials/*
```

```{toctree}
:glob:
:maxdepth: 1
:titlesonly:
:caption: How-to guides

how-to/*
```

```{toctree}
:glob:
:maxdepth: 1
:titlesonly:
:caption: Explanation

explanation/*
```

```{toctree}
:glob:
:maxdepth: 1
:titlesonly:
:caption: Technical Reference

reference/*
```
