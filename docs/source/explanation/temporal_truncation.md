# Temporal truncation

## Mission lifetime constraints

In the detector projection computation for space- and planetary-array detectors,
a truncation is applied at low frequencies: specifically, if the coalescence
happens at time $t_c$, the waveform is set to zero for all times $t$ such that 

$$ t < t_c - t_m,
$$

where $t_m$ is the mission lifetime.
This is an optimistic choice, since it amounts to assuming that the system at hand 
will merge precisely at the end of the mission's lifetime.

This correction is not required for Earth-based detectors, since they are 
necessarily constrained to $f \gtrsim 1 \text{Hz}$, and even the lightest compact 
objects will not take more than a few days to merge from those frequencies, which
is much shorter than any sensible mission duration.

Non-{term}`CBC` sources do not respect these considerations, but at the moment `GWFish_Planetary`
does not offer strong support for them.

## `max_frequency_cutoff` details

This [parameter](parameter-definitions-units) allows one to truncate the waveform at a specific upper frequency.
It is integrated with the mission lifetime constraint, i.e. the "coalescence time"
is adapted to be the time for which the given frequency is reached.

## The `redefine_tf_vectors` parameter

Certain GWFish_Planetary functions (see [here](#api-reference)) offer the boolean parameter `redefine_tf_vectors`.

In the default configuration this is `False`, which means that all relevant
integrals use the fixed frequency grid from the detector definition (for examples,
see [the list of included detectors](#included-detectors)).

Setting `redefine_tf_vectors=True` currently raises `NotImplementedError`. The
option is retained for upstream API compatibility, but the upstream regridding
path does not consistently regenerate the waveform and Fisher derivatives on the
new grids. Use the default `False` path and choose a detector frequency grid with
adequate resolution for the source.