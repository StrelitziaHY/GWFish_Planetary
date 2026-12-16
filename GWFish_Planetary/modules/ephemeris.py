from astropy.coordinates import get_body_barycentric, ICRS, EarthLocation
from astropy.time import Time
from scipy.interpolate import interp1d, CubicSpline
from pathlib import Path
import numpy as np
from abc import abstractmethod
import logging
import GWFish_Planetary.modules.constants as cst
import warnings

class EphemerisInterpolate:
    """This class provides a way to efficiently compute the xyz coordinates 
    of a body in the Solar System, as a function of time, by caching the ephemeris.
    """

    earliest_possible_time = -1000_000_000. # gps time for ~1980
    interp_kind = 1
    min_margin_seconds = 0.
    
    def __init__(self):
        self.interp_gps_time_range = (0,0)
        self.interp_gps_position = None

    @abstractmethod
    def get_icrs_from_times(self, times):
        ...        

    @property
    def time_step_seconds(self):
        # time step of the saved ephemeris
        return 3600*12.

    def compute_xyz_cordinates(self, times):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message=r".*dubious year \(Note \d\)")
            body = self.get_icrs_from_times(times)
            
        body.representation_type = 'cartesian'
        body_x = body.x.si.value
        body_y = body.y.si.value
        body_z = body.z.si.value
        return body_x, body_y, body_z

    def create_position_interp(self, times):
        
        x, y, z = self.compute_xyz_cordinates(times)
        
        return (
            interp1d(times, x, bounds_error=False, fill_value=np.nan, kind=self.interp_kind),
            interp1d(times, y, bounds_error=False, fill_value=np.nan, kind=self.interp_kind),
            interp1d(times, z, bounds_error=False, fill_value=np.nan, kind=self.interp_kind),
        )

    def interpolation_not_computed(self, times):
        """This function will return True if the interpolation has not been computed yet,
        or if the times are outside of the range of the interpolation.
        Otherwise, it will return False.
        """

        if self.interp_gps_position is None:
            return True

        if (
            times[0] < self.interp_gps_time_range[0]
        ) and (
            self.interp_gps_time_range[0] > self.earliest_possible_time
            ):
            return True
        if times[-1] > self.interp_gps_time_range[1]:
            return True
        
        return False

    def get_coordinates(self, times):
        
        if self.interpolation_not_computed(times):
            logging.info('Computing interpolating object')

            t0, t1 = max(times[0], self.earliest_possible_time), times[-1]
            if t1 <= self.earliest_possible_time:
                raise ValueError('Signal must end after 1980 (gps time=0)')
            time_interval = t1 - t0
            if time_interval < self.time_step_seconds:
                time_interval = self.time_step_seconds
            margin = max(time_interval / 10, self.min_margin_seconds)
            self.interp_gps_time_range = t0 - margin, t1 + margin
            if self.min_margin_seconds > 0:
                time_interval += 2 * margin
            # ensure at least two points for linear interpolation, four for cubic
            n_points = int(np.ceil(time_interval / self.time_step_seconds)) + self.interp_kind

            new_times = np.linspace(*self.interp_gps_time_range, num=n_points)

            self.interp_gps_position = self.create_position_interp(new_times)

            logging.info('Finished computing interpolating object')
        
        interp_x, interp_y, interp_z = self.interp_gps_position
        return (
            interp_x(times), 
            interp_y(times), 
            interp_z(times),
        )

    def phase_term(self, ra, dec, timevector, frequencyvector):
    
        theta = np.pi/2. - dec
        
        kx_icrs = -np.sin(theta) * np.cos(ra)
        ky_icrs = -np.sin(theta) * np.sin(ra)
        kz_icrs = -np.cos(theta)

        x, y, z = self.get_coordinates(timevector)

        return (
            x * kx_icrs +
            y * ky_icrs +
            z * kz_icrs
        ) * 2 * np.pi / cst.c * frequencyvector

class BodyEphemeris(EphemerisInterpolate):
    """Barycentric position of any target supported by Astropy/JPL ephemerides."""

    def __init__(self, target, time_step_seconds=3600.):
        super().__init__()
        self.target = str(target).lower()
        self._time_step_seconds = float(time_step_seconds)
        if not np.isfinite(self._time_step_seconds) or self._time_step_seconds <= 0:
            raise ValueError('time_step_seconds must be finite and positive')

    @property
    def time_step_seconds(self):
        return self._time_step_seconds

    def get_icrs_from_times(self, times):
        return get_body_barycentric(
            self.target,
            Time(times, format='gps'),
            ephemeris='jpl'
        )


class MoonEphemeris(BodyEphemeris):
    """Barycentric position of the Moon's centre.

    Cubic interpolation on a one-hour grid keeps the error below a metre; the
    former linear 12-hour grid could differ by up to about 2000 km (6 ms).
    """

    interp_kind = 3

    def __init__(self):
        super().__init__('moon', time_step_seconds=3600.)


class IoEphemeris(BodyEphemeris):
    """Use the Jupiter-system barycenter as an approximate Io position."""

    def __init__(self):
        super().__init__('jupiter', time_step_seconds=3600.)

class EarthEphemeris(EphemerisInterpolate):
    
    @property
    def time_step_seconds(self):
        return 3600.

    def get_icrs_from_times(self, times):
        return get_body_barycentric(
            "earth", 
            Time(times, format='gps'), 
            ephemeris='jpl'
        )

class EarthLocationEphemeris(EphemerisInterpolate):
    
    def __init__(self, location: EarthLocation):
        super().__init__()
        
        self.location = location
    
    @property
    def time_step_seconds(self):
        return 1800.

    def get_icrs_from_times(self, times):
        
        time = Time(times, format='gps')
        
        obslocation = self.location.get_gcrs(time)
        # obslocation.representation_type = 'cartesian'
        
        earth = get_body_barycentric(
            "earth", 
            time, 
            ephemeris='jpl'
        )
    
        return earth + obslocation.data
    
class EarthLocationGCRSEphemeris(EphemerisInterpolate):
    
    def __init__(self, location: EarthLocation):
        super().__init__()
        
        self.location = location
    
    @property
    def time_step_seconds(self):
        return 180.

    def get_icrs_from_times(self, times):
        
        time = Time(times, format='gps')
        
        obslocation = self.location.get_gcrs(time)
            
        return obslocation.data


OBLIQUITY_J2000 = np.deg2rad(84381.406 / 3600.)
ECLIPTIC_TO_ICRS = np.array([
    [1., 0., 0.],
    [0., np.cos(OBLIQUITY_J2000), -np.sin(OBLIQUITY_J2000)],
    [0., np.sin(OBLIQUITY_J2000), np.cos(OBLIQUITY_J2000)],
])


class _CubicBodyEphemeris(EphemerisInterpolate):
    """Barycentric Earth or Sun position, cubic on a six-hour grid."""

    interp_kind = 3
    min_margin_seconds = 3.156e7

    def __init__(self, body):
        super().__init__()
        self.body = body

    @property
    def time_step_seconds(self):
        return 6 * 3600.

    def get_icrs_from_times(self, times):
        return get_body_barycentric(self.body, Time(times, format='gps'), ephemeris='jpl')


class SolarOrbitEphemeris(EphemerisInterpolate):
    """Triangular constellation following the Earth's orbit in ICRS."""

    def __init__(self, arm_length, orbital_offset_angle):
        super().__init__()
        self.arm_length = arm_length
        self.orbital_offset_angle = orbital_offset_angle
        self.earth = _CubicBodyEphemeris('earth')
        self.sun = _CubicBodyEphemeris('sun')

    def _sun_and_centre(self, times):
        sun = np.stack(self.sun.get_coordinates(times), axis=-1)
        earth = np.stack(self.earth.get_coordinates(times), axis=-1)

        earth_helio_ecl = (earth - sun) @ ECLIPTIC_TO_ICRS
        c, s = np.cos(self.orbital_offset_angle), np.sin(self.orbital_offset_angle)
        rotation = np.array([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])
        centre_helio_ecl = earth_helio_ecl @ rotation.T

        longitude = np.arctan2(centre_helio_ecl[:, 1], centre_helio_ecl[:, 0])
        centre = sun + centre_helio_ecl @ ECLIPTIC_TO_ICRS.T
        return sun, centre, longitude

    def get_coordinates(self, times):
        """Barycentric ICRS constellation-centre position in metres."""
        times = np.atleast_1d(times)
        _, centre, _ = self._sun_and_centre(times)
        return centre[:, 0], centre[:, 1], centre[:, 2]

    def spacecraft_positions(self, times):
        """Barycentric ICRS spacecraft positions with shape (n, 3, 3)."""
        times = np.atleast_1d(times)
        _, centre, a = self._sun_and_centre(times)
        a = a[:, np.newaxis]
        b = 2 * np.pi / 3. * np.arange(3)

        offsets = self.arm_length / (2 * np.sqrt(3)) * np.stack((
            0.5 * np.cos(2 * a - b) - 1.5 * np.cos(b),
            0.5 * np.sin(2 * a - b) - 1.5 * np.sin(b),
            -np.sqrt(3) * np.cos(a - b),
        ), axis=-1)

        return centre[:, np.newaxis, :] + offsets @ ECLIPTIC_TO_ICRS.T


DATA_PATH = Path(__file__).resolve().parent.parent / 'data'
DEFAULT_DETECTOR_CONFIG = Path(__file__).resolve().parent.parent / 'detectors.yaml'
LUNAR_FRAME_START = 788572813.
LUNAR_FRAME_END = 2366409618.


def lunar_frame_file(lat, lon, data_path=DATA_PATH):
    """Stored local-frame path for a lunar site, with lat/lon in radians."""
    return Path(data_path) / f'lunar_frame_lat{np.rad2deg(lat):.4f}_lon{np.rad2deg(lon):.4f}.npz'


class LunarStationEphemeris(EphemerisInterpolate):
    """Position and local frame of a station on the lunar surface.

    Unit vertical, north, and east vectors in ICRS are read from the stored site
    frame and interpolated with cubic splines, with frame errors around 1e-7.
    The station position is the Moon's centre plus the lunar radius along the
    local vertical.
    """

    _frames = {}

    def __init__(self, lat, lon, data_path=DATA_PATH):
        super().__init__()
        self.lat = lat
        self.lon = lon
        self.moon = MoonEphemeris()

        file = lunar_frame_file(lat, lon, data_path)
        if file not in self._frames:
            if not file.exists():
                raise FileNotFoundError(
                    f'No stored lunar frame for latitude {np.rad2deg(lat):.4f} deg, '
                    f'longitude {np.rad2deg(lon):.4f} deg ({file.name} is missing). '
                    'Compute it with GWFish_Planetary.modules.ephemeris.compute_lunar_frame(detector_name), '
                    'which reads the position from detectors.yaml (needs lunarsky).'
                )
            with np.load(file) as data:
                self._frames[file] = {
                    'times': data['times'],
                    'radius': float(data['radius']),
                    'splines': {
                        key: CubicSpline(data['times'], data[key], axis=0)
                        for key in ('vertical', 'north', 'east')
                    },
                }
        frame = self._frames[file]

        self.times = frame['times']
        self.radius = frame['radius']
        self._splines = frame['splines']

    def _check_times(self, times):
        times = np.atleast_1d(times)
        if times.min() < self.times[0] or times.max() > self.times[-1]:
            raise ValueError(
                f'Times between GPS {times.min():.0f} and {times.max():.0f} are outside the '
                f'stored lunar frame (GPS {self.times[0]:.0f} to {self.times[-1]:.0f}). '
                'Compute a longer one with GWFish_Planetary.modules.ephemeris.compute_lunar_frame.'
            )
        return times

    def _interpolate(self, times, key):
        result = self._splines[key](times)
        return result / np.linalg.norm(result, axis=-1, keepdims=True)

    def frame(self, times):
        """Unit vectors (vertical, north, east) in ICRS, each with shape (n, 3)."""
        times = self._check_times(times)
        return (
            self._interpolate(times, 'vertical'),
            self._interpolate(times, 'north'),
            self._interpolate(times, 'east'),
        )

    def get_coordinates(self, times):
        """Barycentric ICRS station position in metres, as (x, y, z)."""
        times = self._check_times(times)
        x, y, z = self.moon.get_coordinates(times)
        vertical = self._interpolate(times, 'vertical')
        return (
            x + self.radius * vertical[:, 0],
            y + self.radius * vertical[:, 1],
            z + self.radius * vertical[:, 2],
        )


def compute_lunar_frame(
    detector_name='LGWA',
    config=DEFAULT_DETECTOR_CONFIG,
    gps_start=LUNAR_FRAME_START,
    gps_end=LUNAR_FRAME_END,
    time_step=200 * 60.,
    data_path=DATA_PATH,
):
    """Compute and store a lunar detector's local frame with lunarsky."""
    import yaml
    import astropy.units as u
    from tqdm import tqdm

    try:
        from lunarsky import LunarTopo, MoonLocation, SkyCoord
    except ImportError as error:
        raise ImportError('compute_lunar_frame needs lunarsky: pip install lunarsky') from error

    with open(config) as f:
        detector_def = yaml.safe_load(f)[detector_name]
    if detector_def['detector_class'] != 'lunararray':
        raise ValueError(f'{detector_name} is not a lunararray detector')
    lat = eval(str(detector_def['lat']))
    lon = eval(str(detector_def['lon']))

    location = MoonLocation.from_selenodetic(lon=lon * u.rad, lat=lat * u.rad)
    radius = np.sqrt(location.x**2 + location.y**2 + location.z**2).to(u.m).value

    times = np.arange(gps_start, gps_end + time_step, time_step)
    directions = {'vertical': (90., 0.), 'north': (0., 0.), 'east': (0., 90.)}
    vectors = {key: np.empty((len(times), 3)) for key in directions}

    def unit_vectors(gps_times):
        obstime = Time(gps_times, format='gps')
        topo = LunarTopo(obstime=obstime, location=location)
        result = {}
        for key, (alt, az) in directions.items():
            coord = SkyCoord(
                alt=np.full(obstime.shape, alt) * u.deg,
                az=np.full(obstime.shape, az) * u.deg,
                frame=topo,
            ).transform_to(ICRS())
            result[key] = np.reshape(coord.cartesian.xyz.value.T, (-1, 3))
        return result

    chunk = 1000
    for start in tqdm(range(0, len(times), chunk), desc=f'lunar frame for {detector_name}'):
        block = times[start:start + chunk]
        try:
            result = unit_vectors(block)
        except Exception:
            single = [unit_vectors(np.array([t])) for t in block]
            result = {key: np.concatenate([r[key] for r in single]) for key in directions}
        for key in directions:
            vectors[key][start:start + len(block)] = result[key]

    if not (
        np.allclose(np.einsum('ti,ti->t', vectors['vertical'], vectors['north']), 0, atol=1e-6)
        and np.allclose(np.cross(vectors['north'], vectors['vertical']), vectors['east'], atol=1e-6)
    ):
        raise RuntimeError('lunarsky returned a local frame that is not orthonormal and right-handed')

    file = lunar_frame_file(lat, lon, data_path)
    file.parent.mkdir(parents=True, exist_ok=True)
    np.savez(file, times=times, lat=lat, lon=lon, radius=radius, **vectors)
    logging.info(f'Saved the lunar frame of {detector_name} to {file}')
    return file

