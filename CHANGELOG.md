# Changelog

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
