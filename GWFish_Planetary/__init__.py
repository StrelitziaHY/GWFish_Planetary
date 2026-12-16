"""Planetary-body detector networks and Fisher-matrix analysis built on GWFish."""

from . import modules
from .modules import (
    auxiliary,
    bodies,
    bodynoise,
    constants,
    detection,
    ephemeris,
    fft,
    fishermatrix,
    horizon,
    minimax_tilting_sampler,
    priors,
    utilities,
    waveforms,
)

__version__ = '1.0.0'
