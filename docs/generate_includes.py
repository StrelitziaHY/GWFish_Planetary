from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import yaml

from GWFish_Planetary.modules.detection import Detector

ITEM_PREFIX = '    - '
BASE_PATH = Path(__file__).resolve().parent.parent
IMG_FOLDER = BASE_PATH / 'docs' / 'source' / 'figures'


def format_number(number):
    if number < 1e-10:
        return '$0$'
    if number < 1e-2 or number > 1e2:
        exp = np.floor(np.log10(number))
        fractional_part = number / 10**exp
        if np.isclose(fractional_part, 1, rtol=1e-2):
            return f'$10^{{{exp:.0f}}}$'
        if np.isclose(fractional_part, np.round(fractional_part), rtol=1e-2):
            return f'${fractional_part:.0f} \\times 10^{{{exp:.0f}}}$'
        return f'${fractional_part:.2f} \\times 10^{{{exp:.0f}}}$'
    if np.isclose(number, np.round(number), rtol=1e-2):
        return f'${number:.0f}$'
    return f'${number:.2f}$'


def frequencyvector_description(detector):
    fmin = float(eval(str(detector['fmin'])))
    fmax = float(eval(str(detector['fmax'])))
    if detector['spacing'] == 'geometric':
        return ITEM_PREFIX + (
            f'geometric frequency vector with {detector["npoints"]} points '
            f'between {format_number(fmin)} Hz and {format_number(fmax)} Hz;\n')
    if detector['spacing'] == 'linear':
        df = float(eval(str(detector['df'])))
        npoints = int((fmax - fmin) / df) + 1
        return ITEM_PREFIX + (
            f'linear frequency vector from {format_number(fmin)} Hz to '
            f'{format_number(fmax)} Hz with spacing {format_number(df)} Hz '
            f'({npoints} points);\n')
    raise ValueError(f'Invalid spacing {detector["spacing"]!r}')


def dutyfactor_description(detector):
    duty_factor = float(eval(str(detector['duty_factor'])))
    return ITEM_PREFIX + f'duty factor {duty_factor:.0%};\n'


def save_psd_plot(detector_name, detector, psd_data):
    plt.loglog(psd_data[:, 0], np.sqrt(psd_data[:, 1]))
    plotrange = np.fromstring(detector['plotrange'], dtype=float, sep=',')
    plt.xlabel('Frequency [Hz]')
    plt.ylabel('Strain ASD [Hz$^{-1/2}$]')
    plt.xlim(plotrange[:2])
    plt.ylim(plotrange[2:])
    plt.grid(visible=True, which='both')
    plt.tight_layout()
    save_path = IMG_FOLDER / f'psd_{detector_name}.png'
    plt.savefig(save_path)
    plt.close()
    return save_path


def psd_description(detector_name, detector):
    instance = Detector(detector_name)
    image_path = save_psd_plot(
        detector_name, detector, instance.components[0].psd_data)
    if detector['detector_class'] == 'bodyarray':
        description = ITEM_PREFIX + (
            f'PSD generated from the {detector["instrument"]} displacement '
            f'instrument model and the {detector["body"]} solid-body response;\n')
    else:
        psd_path = (BASE_PATH / 'GWFish_Planetary' / 'detector_psd'
                    / detector['psd_data'])
        description = ITEM_PREFIX + (
            f'power spectral density data file: `{psd_path.relative_to(BASE_PATH)}`;\n')
    image_include = (
        f'\n```{{image}} ../figures/{image_path.name}\n'
        ':width: 30%\n:align: right\n```\n\n')
    return description, image_include


def location_description(detector, location='earth'):
    lat = float(eval(str(detector['lat'])))
    lon = float(eval(str(detector['lon'])))
    if location == 'earth':
        return ITEM_PREFIX + (
            f'location: [{lat:.7f} radians N, {lon:.7f} radians E]'
            f'(https://www.google.com/maps/place/{np.rad2deg(lat):.7f},'
            f'{np.rad2deg(lon):.7f}) on the Earth;\n')
    return ITEM_PREFIX + (
        f'location: {lat:.7f} radians N, {lon:.7f} radians E on {location};\n')


def shape_class_description(detector):
    detector_class = detector['detector_class']
    if detector_class == 'earthDelta':
        arm_azimuth = float(eval(str(detector['azimuth'])))
        assert np.isclose(float(eval(str(detector['opening_angle']))), np.pi / 3)
        return ITEM_PREFIX + (
            'Triangle-shaped detector on the Earth, with an opening angle of '
            f'$\\pi/3$ radians and an arm azimuth of {format_number(arm_azimuth)} rad;\n')
    if detector_class == 'earthL':
        arm_azimuth = float(eval(str(detector['azimuth'])))
        assert np.isclose(float(eval(str(detector['opening_angle']))), np.pi / 2)
        return ITEM_PREFIX + (
            'L-shaped detector on the Earth, with an opening angle of '
            f'$\\pi/2$ radians and an arm azimuth of {format_number(arm_azimuth)} rad;\n')
    if detector_class in {'lunararray', 'bodyarray'}:
        azimuth = detector['azimuth']
        arm_azimuth = 0. if azimuth is None else float(eval(str(azimuth)))
        location = ('the Moon' if detector_class == 'lunararray'
                    else detector['body'])
        return ITEM_PREFIX + (
            f'Detector on {location} with a seismometer azimuth of '
            f'{format_number(arm_azimuth)} rad;\n')
    if detector_class == 'satellitesolarorbit':
        offset = float(eval(str(detector['orbital_offset_angle'])))
        direction = 'behind' if offset < 0 else 'ahead of'
        return ITEM_PREFIX + (
            'Space-based detector in orbit around the Sun, '
            f'{format_number(abs(np.rad2deg(offset)))} deg {direction} the Earth;\n')
    raise ValueError(f'Invalid detector class {detector_class!r}')


def lifetime_description(detector):
    lifetime = float(eval(str(detector['mission_lifetime'])))
    seconds_per_year = 31557600.
    seconds_per_month = 2629800.
    if lifetime / seconds_per_year > 1:
        return ITEM_PREFIX + (
            f'Detector lifetime: {format_number(lifetime / seconds_per_year)} years;\n')
    if lifetime / seconds_per_month > 1:
        return ITEM_PREFIX + (
            f'Detector lifetime: {format_number(lifetime / seconds_per_month)} months;\n')
    return ITEM_PREFIX + f'Detector lifetime: {format_number(lifetime)} seconds;\n'


def main():
    autogen_path = Path(__file__).resolve().parent / 'source' / 'detectors_autogen.inc'
    yaml_path = BASE_PATH / 'GWFish_Planetary' / 'detectors.yaml'
    IMG_FOLDER.mkdir(parents=True, exist_ok=True)
    with open(yaml_path, encoding='utf-8') as stream:
        yaml_data = yaml.safe_load(stream)
    with open(autogen_path, 'w', encoding='utf-8') as output:
        for detector_name, detector in yaml_data.items():
            psd_text, image_include = psd_description(detector_name, detector)
            if detector_name != 'LISA':
                output.write(image_include)
            output.write(f'- {detector_name}\n')
            output.write(shape_class_description(detector))
            if detector['detector_class'] in {
                    'lunararray', 'bodyarray', 'satellitesolarorbit'}:
                output.write(lifetime_description(detector))
            if detector['detector_class'] in {'earthDelta', 'earthL'}:
                output.write(location_description(detector))
            elif detector['detector_class'] == 'lunararray':
                output.write(location_description(detector, location='the Moon'))
            elif detector['detector_class'] == 'bodyarray':
                output.write(location_description(detector, location=detector['body']))
            output.write(dutyfactor_description(detector))
            output.write(frequencyvector_description(detector))
            output.write(psd_text)


if __name__ == '__main__':
    main()
