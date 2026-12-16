"""Registry access for solid-body response, rotation, and ephemeris metadata."""

from functools import lru_cache
from pathlib import Path

import numpy as np
import yaml

BODY_DATA = Path(__file__).resolve().parent.parent / 'body_data'


@lru_cache(maxsize=None)
def _registry():
    with open(BODY_DATA / 'bodies.yaml', encoding='utf-8') as stream:
        return yaml.safe_load(stream)


def available_bodies():
    """Return registered body names."""
    return tuple(_registry())


def body_spec(body):
    """Return the metadata entry for a registered body."""
    body = str(body).lower()
    try:
        return _registry()[body]
    except KeyError as exc:
        raise ValueError(
            f'Unknown body {body!r}; registered bodies: {", ".join(available_bodies())}'
        ) from exc


def rotation_spec(body):
    """Return pole angles in radians and rotation period in seconds."""
    spec = body_spec(body)
    period = float(spec['rotation_period_days']) * 86400.
    if not np.isfinite(period) or period <= 0:
        raise ValueError(f'Rotation period must be finite and positive for {body!r}')
    return {
        'pole_ra': np.deg2rad(spec['rotation_pole_ra_deg']),
        'pole_dec': np.deg2rad(spec['rotation_pole_dec_deg']),
        'period': period,
    }
