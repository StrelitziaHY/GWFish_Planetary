"""Zero-noise likelihood for posterior sampling with GWFish signal models.

The data are a noise-free injection, so the log-likelihood is
ln L(theta) = -1/2 * sum_detectors <h(theta) - h(theta0), h(theta) - h(theta0)>.
"""

import numpy as np

from . import auxiliary as aux
from . import detection as det
from . import waveforms as wf


def detector_signal(parameters, detector, waveform_model=wf.DEFAULT_WAVEFORM_MODEL,
                    waveform_class=wf.LALFD_Waveform, f_ref=wf.DEFAULT_F_REF):
    """Signal projected onto one detector, as in ``compute_detector_fisher``."""
    data_params = {'frequencyvector': detector.frequencyvector, 'f_ref': f_ref}
    waveform = waveform_class(waveform_model, parameters, data_params)
    polarizations = waveform()
    return det.projection(parameters, detector, polarizations, waveform.t_of_f)


class ZeroNoiseLikelihood:
    """Gaussian likelihood of a noise-free injection in a detector network."""

    def __init__(self, network, injection_parameters, waveform_model=wf.DEFAULT_WAVEFORM_MODEL,
                 waveform_class=wf.LALFD_Waveform, f_ref=wf.DEFAULT_F_REF):
        self.network = network
        self.injection_parameters = {
            key: float(value) for key, value in dict(injection_parameters).items()
        }
        self.waveform_model = waveform_model
        self.waveform_class = waveform_class
        self.f_ref = f_ref
        self.data = [
            self._signal(detector, self.injection_parameters)
            for detector in network.detectors
        ]

    def _signal(self, detector, parameters):
        return detector_signal(
            parameters, detector, self.waveform_model,
            self.waveform_class, self.f_ref,
        )

    def full_parameters(self, parameters):
        """Return injection parameters updated with the supplied values."""
        full = dict(self.injection_parameters)
        full.update({key: float(value) for key, value in parameters.items()})
        return full

    def log_likelihood(self, parameters):
        """Log-likelihood up to a constant; zero at the injection."""
        full = self.full_parameters(parameters)
        total = 0.
        for detector, data in zip(self.network.detectors, self.data):
            residual = data - self._signal(detector, full)
            total += np.sum(aux.scalar_product(residual, residual, detector))
        return float(-0.5 * total)

    def network_snr(self):
        """Optimal network SNR of the injection."""
        return float(np.sqrt(sum(
            np.sum(aux.scalar_product(data, data, detector))
            for detector, data in zip(self.network.detectors, self.data)
        )))


def bilby_likelihood(zero_noise_likelihood):
    """Wrap a :class:`ZeroNoiseLikelihood` as a ``bilby.Likelihood``."""
    import bilby

    class GWFishLikelihood(bilby.Likelihood):

        def __init__(self, likelihood):
            super().__init__()
            self.gwfish_likelihood = likelihood

        def log_likelihood(self, parameters=None):
            if parameters is None:
                parameters = self.parameters
            return self.gwfish_likelihood.log_likelihood(parameters)

        def log_likelihood_ratio(self, parameters=None):
            return self.log_likelihood(parameters) - self.noise_log_likelihood()

        def noise_log_likelihood(self):
            return 0.

    return GWFishLikelihood(zero_noise_likelihood)
