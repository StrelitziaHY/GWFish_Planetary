"""Instrument displacement noise and equivalent strain noise for solid-body arrays."""

from functools import lru_cache

import numpy as np
import yaml
from scipy.interpolate import interp1d

from GWFish_Planetary.modules.bodies import BODY_DATA, body_spec

_K_B = 1.380649e-23
_T_TEM = 300.0
_M_TM = 1.2
_F_TH = 4.6e-3
_F_X = 4.0
_PHI = 1e-7
_ETA = 1e-3
_L_C = 0.10
_L_R = 0.12
_LAM = 1064e-9
_H_PL = 6.62607015e-34
_C = 2.99792458e8
_P_LASER = 20e-3


def _sa_thermal(f):
    """Return the TX thermal acceleration-noise PSD in (m/s^2)^2/Hz."""
    return (8 * np.pi * _K_B * _T_TEM / _M_TM
            * (_F_TH**2 / f + ((_L_R + _L_C) / _L_R)**2 * f**3 / _F_X**2 * _ETA)
            * _PHI)


def _sa_readout(f):
    """Return the TX readout acceleration-noise PSD in (m/s^2)^2/Hz."""
    return (4 * np.pi**2 * _LAM * _H_PL * _C / _P_LASER
            * (_L_R / _L_C)**2
            * np.abs(_F_TH**2 * (1 + 1j * _PHI) - f**2)**2)


def accel_asd_tx(f):
    """Return the TX acceleration-noise ASD in m/s^2/sqrt(Hz)."""
    f = np.asarray(f, dtype=float)
    return np.sqrt(_sa_thermal(f) + np.abs(_sa_readout(f)))


# Digitized single-sensor displacement-ASD anchors from Ajith et al. (2025), Fig. 2.
_LGWA_NB_ANCHORS = np.array([
    (0.02, 1.0e-11), (0.03, 4.7e-12), (0.05, 1.25e-12), (0.1, 2.6e-13),
    (0.2, 6.0e-14), (0.3, 2.1e-14), (0.5, 7.2e-15), (1.0, 3.6e-15),
    (2.0, 3.0e-15), (10.0, 2.0e-15),
])
_LGWA_SI_ANCHORS = np.array([
    (0.02, 1.3e-12), (0.03, 5.3e-13), (0.05, 1.9e-13), (0.1, 3.3e-14),
    (0.2, 7.1e-15), (0.3, 3.3e-15), (0.5, 9.3e-16), (1.0, 4.0e-16),
    (2.0, 2.9e-16), (10.0, 7.0e-17),
])


def _anchor_interp(f, anchors):
    f = np.asarray(f, dtype=float)
    return np.exp(np.interp(
        np.log(f), np.log(anchors[:, 0]), np.log(anchors[:, 1])))


def instrument_displacement_asd(instrument, f):
    """Return single-sensor displacement-noise ASD in m/sqrt(Hz)."""
    instrument = str(instrument).lower()
    f = np.asarray(f, dtype=float)
    if instrument == 'tx':
        return accel_asd_tx(f) / (2 * np.pi * f)**2
    if instrument == 'lgwa_nb':
        return _anchor_interp(f, _LGWA_NB_ANCHORS)
    if instrument == 'lgwa_si':
        return _anchor_interp(f, _LGWA_SI_ANCHORS)
    raise ValueError(f'Unknown instrument: {instrument!r}')


_RESPONSE_CACHE = {}


def load_response(body):
    """Return an interpolator for the registered horizontal response amplitude."""
    body = str(body).lower()
    if body not in _RESPONSE_CACHE:
        spec = body_spec(body)
        data = np.loadtxt(
            BODY_DATA / spec['response_file'],
            skiprows=spec['response_skiprows'],
        )
        f_data = data[:, 0]
        T_data = np.abs(data[:, spec['horizontal_response_column']])
        if (data.ndim != 2 or len(f_data) < 2
                or np.any(~np.isfinite(f_data)) or np.any(f_data <= 0)
                or np.any(np.diff(f_data) <= 0)
                or np.any(~np.isfinite(T_data)) or np.any(T_data <= 0)):
            raise ValueError(f'Invalid response frequency or amplitude data for {body!r}')
        _RESPONSE_CACHE[body] = interp1d(
            np.log(f_data), np.log(T_data), kind='linear',
            bounds_error=False, fill_value=np.nan)
    interp = _RESPONSE_CACHE[body]
    return lambda f: np.exp(interp(np.log(np.asarray(f, dtype=float))))


def response_valid_range(body):
    """Return the registered closed frequency interval in Hz."""
    return tuple(body_spec(body)['valid_range_hz'])


@lru_cache(maxsize=None)
def _terrain_profiles():
    with open(BODY_DATA / 'terrain_profiles.yaml', encoding='utf-8') as stream:
        return yaml.safe_load(stream)['profiles']


def available_terrain_profiles():
    """Return the registered terrain-profile names."""
    return tuple(_terrain_profiles())


def terrain_profile_spec(profile):
    """Return and validate a named terrain-profile definition."""
    try:
        spec = _terrain_profiles()[profile]
    except KeyError as exc:
        raise ValueError(
            f'Unknown terrain profile {profile!r}; registered profiles: '
            f'{", ".join(available_terrain_profiles())}') from exc
    if spec['interpolation'] != 'linear_in_log10_frequency':
        raise ValueError(f"Unsupported interpolation: {spec['interpolation']!r}")

    knots = np.asarray(spec['frequency_hz'], dtype=float)
    factors = np.asarray(spec['factor'], dtype=float)
    if (knots.ndim != 1 or factors.ndim != 1 or len(knots) != len(factors)
            or len(knots) == 0):
        raise ValueError(f'Invalid knots for terrain profile {profile!r}')
    if (np.any(knots <= 0) or np.any(np.diff(knots) <= 0)
            or np.any(factors <= 0)
            or not np.all(np.isfinite(knots))
            or not np.all(np.isfinite(factors))):
        raise ValueError(
            f'Terrain knots and factors must be finite and positive: {profile!r}')
    return spec


def terrain_amplification(f, terrain_factor=10.0, profile=None):
    """Return scalar amplification or interpolate F linearly in log10(f)."""
    if profile is None:
        terrain_factor = float(terrain_factor)
        if not np.isfinite(terrain_factor) or terrain_factor <= 0:
            raise ValueError('terrain_factor must be finite and positive')
        return terrain_factor

    spec = terrain_profile_spec(profile)
    knots = np.asarray(spec['frequency_hz'], dtype=float)
    factors = np.asarray(spec['factor'], dtype=float)
    f = np.asarray(f, dtype=float)
    return np.interp(np.log10(f), np.log10(knots), factors)


HORIZONTAL_RESPONSE_FACTOR = 2.0


def strain_psd(body, instrument, f, n_stations=4.0, terrain_factor=10.0,
               terrain_factor_profile=None):
    """Return one-sided equivalent strain PSD in 1/Hz, using response 2*T."""
    if not np.isfinite(n_stations) or n_stations <= 0:
        raise ValueError('n_stations must be finite and positive')
    f = np.asarray(f, dtype=float)
    x_n = instrument_displacement_asd(instrument, f)
    T = load_response(body)(f)
    response = HORIZONTAL_RESPONSE_FACTOR * T
    amplification = terrain_amplification(
        f, terrain_factor, terrain_factor_profile)
    S_h = x_n**2 / (
        response**2 * float(n_stations) * amplification**2)
    lo, hi = response_valid_range(body)
    S_h = np.where(
        (f >= lo) & (f <= hi) & np.isfinite(T), S_h, np.inf)
    return S_h


def characteristic_strain(body, instrument, f, n_stations=4.0, terrain_factor=10.0,
                          terrain_factor_profile=None):
    """Return dimensionless characteristic strain noise sqrt(f*S_h)."""
    f = np.asarray(f, dtype=float)
    return np.sqrt(f * strain_psd(
        body, instrument, f, n_stations, terrain_factor, terrain_factor_profile))
