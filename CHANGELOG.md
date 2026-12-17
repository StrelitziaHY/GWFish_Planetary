# Changelog

## Unreleased

- Synchronized upstream GWFish through `8d91053da1c0c1cf1ca68bf9572b770e826a7211`.
- Adopted LAL's Fourier convention for built-in and LAL waveforms, corrected the
  coalescence-time derivative sign, and switched merger-phase derivatives to
  finite differences.
- Added accurate ICRS LISA orbital geometry and barycentric delays, corrected
  off-diagonal arm-response terms, and corrected the T-channel noise PSD.
- Added accurate `lunararray` station frames and positions from the supplied
  2005--2055 lunar-frame data; default Moon positions now use cubic one-hour
  interpolation.
- Added the zero-noise likelihood and Bilby adapter.
- Updated ET and Cosmic Explorer PSDs and detector catalog naming; added the
  required LISA orbital offset. Adopted the upstream 15 km L-shaped ET default.
- Restored tracking of the original LGWA PSD and corrected KAGRA PSD filename
  casing for case-sensitive platforms.
- Recomputed and validated `calc_Dione_F` and `calc_localization_time`; other
  older workspace archives may predate this synchronization.

## 1.0.0

- Renamed the package and import namespace to `GWFish_Planetary` while retaining
  the upstream GWFish detector, network, horizon, and Fisher interfaces.
- Added generic solid-body arrays, registered response tables, custom instrument
  displacement noise, fixed-epoch rotation, and Astropy/JPL body ephemerides.
- Added scalar and frequency-dependent terrain amplification profiles.
- Standardized custom horizontal solid-body channels on the `2*T` response
  convention.
- Added explicit warnings for the Io and Dione host-system barycenter position
  proxies.
- Corrected the built-in IMRPhenomD phase derivative to use geometric frequency
  and endpoint clamping.
- Corrected network Fisher return values, input-list handling, option forwarding,
  and failed-inversion outputs without changing the SVD inversion algorithm.
- Updated PSD utilities, detector registration, detection reporting, the CBC
  example, packaging, and generated documentation.
- Removed the unusable `VIR_O2` entry because its referenced PSD file was absent.
