from pathlib import Path

import numpy as np
import pandas as pd
import yaml

import GWFish_Planetary.modules as gw

DEFAULT_CONFIG = Path(__file__).parent.parent / 'detectors.yaml'


def get_available_detectors(config=DEFAULT_CONFIG):
    """
    Get the available detectors in the GWFish package, 
    as listed in the .yaml file

    Returns
    -------
    list
        List of available detectors.
    """
    with open(config) as f:
            doc = yaml.safe_load(f)
    return doc.keys()

def get_detector_characteristics(detector_name):
    """
    Get the characteristics of a specific detector

    Parameters
    ----------
    detector_name : str
        Name of the detector

    Returns
    -------
    dict
        Dictionary containing the characteristics of the detector
    """
    with open(DEFAULT_CONFIG) as f:
        doc = yaml.safe_load(f)
    return doc[detector_name]

def get_detector_psd(detector_name):
    """
    Get the Power Spectral Density of a detector

    Parameters
    ----------
    detector_name : str
        Name of the detector

    Returns
    -------
    numpy.ndarray
        Power Spectral Density of the detector
    """
    detector = gw.detection.Detector(detector_name)
    return detector.components[0].psd_data.copy()
    
def add_new_detector(detector_name, dictionary, config=DEFAULT_CONFIG):
    """
    Create a .yaml file from a dictionary

    Parameters
    ----------
    detector_name : str
        Name of the detector
    dictionary : dict
        Dictionary to be saved to the .yaml file
    config : str, optional
    """
    dictionary = dictionary.copy()
    required = {'duty_factor', 'detector_class', 'fmin', 'fmax', 'spacing'}
    detector_class = dictionary.get('detector_class')
    if detector_class in {'earthDelta', 'earthL'}:
        required.update({'lat', 'lon', 'opening_angle', 'azimuth', 'psd_data'})
    elif detector_class == 'lunararray':
        required.update({
            'lat', 'lon', 'azimuth', 'psd_data', 'number_stations',
            'mission_lifetime'})
    elif detector_class == 'bodyarray':
        required.update({'body', 'instrument', 'lat', 'lon', 'azimuth',
                         'mission_lifetime'})
    elif detector_class == 'satellitesolarorbit':
        required.update({'arm_length', 'psd_data', 'mission_lifetime'})
    else:
        raise ValueError(f'Unsupported detector_class: {detector_class!r}')
    if dictionary.get('spacing') == 'linear':
        required.add('df')
    elif dictionary.get('spacing') == 'geometric':
        required.add('npoints')
    else:
        raise ValueError('spacing must be either linear or geometric')

    missing = sorted(required.difference(dictionary))
    if missing:
        raise KeyError(f'Missing detector keys: {", ".join(missing)}')
    dictionary.setdefault('plotrange', '3, 1000, 1e-25, 1e-20')

    with open(config, encoding='utf-8') as stream:
        existing = yaml.safe_load(stream) or {}
        if detector_name in existing:
            raise ValueError(f'Detector {detector_name!r} already exists')
    with open(config, 'a' if existing else 'w', encoding='utf-8') as stream:
        yaml.safe_dump({detector_name: dictionary}, stream, indent=8)


def get_fd_signal(parameters, detector_name, waveform_model, f_ref=gw.waveforms.DEFAULT_F_REF):
    """
    Get the frequency domain signal projected onto the detector from a waveform model 
    and a set of parameters

    Parameters
    ----------
    parameters : pandas.DataFrame
        DataFrame containing the parameters of the event
    network : gw.DetectorNetwork

    waveform_model : str

    Returns
    -------
    numpy.ndarray
        Signal projected onto the detector
    """

    # The waveform model can be accessed through the waveform_class attribute,
    # which requires the waveform_model and the data_params and the parameters of the event
    detector = gw.detection.Detector(detector_name)
    waveform_class = gw.waveforms.LALFD_Waveform
    data_params = {
            'frequencyvector': detector.frequencyvector,
            'f_ref': f_ref
        }
    waveform_obj = waveform_class(waveform_model, parameters.iloc[0], data_params)
    wave = waveform_obj()
    t_of_f = waveform_obj.t_of_f

    # The waveform is then projected onto the detector taking into account the Earth rotation 
    # by passing at each frequency step the time of the waveform at the detector
    signal = gw.detection.projection(parameters.iloc[0], detector, wave, t_of_f)

    return signal, t_of_f


def get_snr(parameters, network, waveform_model, f_ref=gw.waveforms.DEFAULT_F_REF):
    """
    Get the Signal-to-Noise Ratio of single detectors and combined in a network

    Parameters
    ----------
    parameters : pandas.DataFrame
        DataFrame containing the parameters of the event
    network : gw.DetectorNetwork
        Detector network
    waveform_model : str
        Waveform model

    Returns
    -------
    pandas.DataFrame
        Signal-to-Noise Ratio in individual detectors and in the network
    """
    waveform_class = gw.waveforms.LALFD_Waveform

    nsignals = len(parameters)
    
    # The SNR is then computed by taking the norm of the signal projected onto the detector
    # and dividing by the noise of the detector
    snrs = {}
    for i in range(nsignals):
        snr = {}
        for detector in network.detectors:
            data_params = {
                'frequencyvector': detector.frequencyvector,
                'f_ref': f_ref
            }
            waveform_obj = waveform_class(waveform_model, parameters.iloc[i], data_params)
            wave = waveform_obj()
            t_of_f = waveform_obj.t_of_f
            signal = gw.detection.projection(parameters.iloc[i], detector, wave, t_of_f)

            snr[detector.name] = np.sqrt(np.sum(gw.detection.SNR(detector, signal)**2))

        snr['network'] = np.sqrt(np.sum([snr[detector.name]**2 for detector in network.detectors]))
        snrs['event_' + str(i)] = snr

    return pd.DataFrame.from_dict(snrs, orient='index')

 