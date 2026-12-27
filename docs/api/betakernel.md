# Beta attenuation curves from Geant4

`eprdating.betakernel`

Beta attenuation in planar layers with curves simulated with Geant4.

An alternative to the one-group transport of `onegroup`
(`ToothLayers(transport="geant4")`). One-group theory replaces the spectrum
of an emitter by electrons of its mean energy, which move in two directions.
Here every segment of the decay chains has curves simulated with Geant4 for
the full spectra: the dose at each depth of the enamel from a source in the
medium beside it, and what a source in the enamel itself misses near that
boundary (`tools/beta_kernels.py`, `tests/validation/geant4`).

A source layer of finite thickness is a half-space minus the half-space that
starts at its far side, and the layers in between count as the thickness of
enamel that attenuates the same (the ratio is that of the one-group theory).
The curves were simulated for silica and for the default dentine; the dose of
other compositions changes only through their stopping power. The tests compare the result with simulations
of whole teeth and with DosiVox.

**Contents:** [`segment_fraction`](#segment_fraction)

### `segment_fraction`

`segment_fraction(layers, target: int, z0: float, z1: float, segment: str) -> float`

Mean dose between the mass depths `z0` and `z1` of the layer
`target` (enamel) over the infinite-matrix dose of the source, for a
segment ("U238", "U234", "Th230", "Rn222", "U235", "Pa231", "Th", "K").

`layers` as in `solve_fluence`: the first and
the last are the sediment.
