# Beta attenuation against DosiVox and Geant4

Is the one-group theory a good description of the beta dose that the enamel
of a tooth receives? ROSY uses it and EPRdating reproduces ROSY with it
(`ROSY_FINDINGS.md`), but both could share the error of the theory. Here it is
compared with programs that follow every electron.

## What was simulated

A plane tooth with the default materials and densities of `ToothLayers`:
sediment (silica, 2.0 g/cm³) | enamel (3.0) | dentine (2.82) | sediment.
The result is the mean dose in the enamel over the infinite-matrix dose of the
source, which is what `ToothLayers.chain_fraction` gives.

1. **DosiVox** (Martin, Incerti & Mercier 2015; https://github.com/crp2a/DosiVox), the original
   program, with Geant4 10.1 and its own U, Th and K spectra: one column of
   voxels of 200 × 200 mm and the probe detector in the middle. 0.6 to 3 million
   betas per case.
2. **Geant4 11.3.2** with whole teeth (`geant4/tooth_layers.cc`): electrons of 23
   energies from 10 keV to 3.3 MeV, folded with the spectrum of every emitter
   (`geant4/decay_electrons.cc`, from the decay data of Geant4, conversion
   electrons included) and added with the energies per decay of Adamiec &
   Aitken (1998) that EPRdating uses.
3. **Curves** of the dose beside a boundary (`geant4/interface.cc`), the ones
   behind `ToothLayers(transport="geant4")`.

`geant4/campaign.py` runs and collects them, `geant4/results.json` has the
results and `test_geant4.py` locks the agreement in.

## Results

DosiVox, 2000 µm of dentine. Dose over the infinite-matrix dose, and difference of each option with it:

| Enamel (µm) | Source | Chain | DosiVox | one-group | curves |
|---|---|---|---|---|---|
| 1000 | enamel | U | 0.718 | −2 % | +1 % |
| 1000 | enamel | Th | 0.751 | −3 % | +1 % |
| 1000 | enamel | K | 0.760 | −7 % | 0 % |
| 1000 | dentine | U | 0.132 | +6 % | −1 % |
| 1000 | dentine | Th | 0.116 | +11 % | 0 % |
| 1000 | dentine | K | 0.114 | +22 % | +2 % |
| 1000 | sediment | U | 0.136 | +9 % | +1 % |
| 1000 | sediment | Th | 0.120 | +14 % | −1 % |
| 1000 | sediment | K | 0.116 | +26 % | +3 % |
| 500 | enamel | U | 0.562 | −6 % | 0 % |
| 500 | enamel | Th | 0.609 | −9 % | +1 % |
| 500 | enamel | K | 0.578 | −13 % | −1 % |
| 500 | dentine | U | 0.205 | +8 % | 0 % |
| 500 | dentine | Th | 0.186 | +12 % | 0 % |
| 500 | dentine | K | 0.201 | +16 % | +3 % |
| 500 | sediment | U | 0.219 | +8 % | −1 % |
| 500 | sediment | Th | 0.192 | +16 % | −1 % |
| 500 | sediment | K | 0.207 | +18 % | +2 % |

Whole teeth with Geant4, difference of each option with them:

| Enamel (µm) | Dentine (µm) | Water of the sediment | Removed on each side (µm) | Source | U: one-group, curves | Th: one-group, curves | K: one-group, curves |
|---|---|---|---|---|---|---|---|
| 1000 | 2000 | 0 | 0 | enamel | −3 %, 0 % | −4 %, 0 % | −6 %, +1 % |
| 1000 | 2000 | 0 | 50 | enamel | −2 %, 0 % | −4 %, 0 % | −6 %, +1 % |
| 1000 | 2000 | 0 | 0 | dentine | +8 %, +2 % | +13 %, +2 % | +20 %, +1 % |
| 1000 | 2000 | 0 | 50 | dentine | +9 %, +2 % | +13 %, +2 % | +24 %, +1 % |
| 1000 | 2000 | 0 | 0 | sediment | +8 %, 0 % | +15 %, 0 % | +22 %, 0 % |
| 1000 | 2000 | 0 | 50 | sediment | +9 %, 0 % | +15 %, 0 % | +25 %, 0 % |
| 500 | 2000 | 0 | 0 | enamel | −7 %, 0 % | −9 %, 0 % | −11 %, 0 % |
| 500 | 2000 | 0 | 50 | enamel | −7 %, 0 % | −9 %, 0 % | −12 %, 0 % |
| 500 | 2000 | 0 | 0 | dentine | +10 %, +2 % | +15 %, +2 % | +15 %, +2 % |
| 500 | 2000 | 0 | 50 | dentine | +12 %, +2 % | +16 %, +2 % | +17 %, +2 % |
| 500 | 2000 | 0 | 0 | sediment | +10 %, 0 % | +16 %, 0 % | +16 %, 0 % |
| 500 | 2000 | 0 | 50 | sediment | +11 %, +1 % | +18 %, 0 % | +18 %, 0 % |
| 300 | 2000 | 0 | 0 | enamel | −12 %, −1 % | −16 %, −1 % | −16 %, −1 % |
| 300 | 2000 | 0 | 50 | enamel | −13 %, −1 % | −16 %, −1 % | −17 %, −1 % |
| 300 | 2000 | 0 | 0 | dentine | +11 %, +3 % | +17 %, +3 % | +13 %, +3 % |
| 300 | 2000 | 0 | 50 | dentine | +13 %, +3 % | +18 %, +3 % | +14 %, +2 % |
| 1000 | 500 | 0 | 0 | dentine | +13 %, +2 % | +17 %, +2 % | +13 %, +2 % |
| 1000 | 500 | 0 | 50 | dentine | +14 %, +2 % | +17 %, +2 % | +15 %, +2 % |
| 1000 | 500 | 0 | 0 | sediment | +7 %, 0 % | +13 %, 0 % | +28 %, −1 % |
| 1000 | 500 | 0 | 50 | sediment | +7 %, +1 % | +13 %, 0 % | +32 %, 0 % |
| 1000 | 2000 | 0.2 | 0 | sediment | +8 %, −1 % | +15 %, −1 % | +22 %, −2 % |
| 1000 | 2000 | 0.2 | 50 | sediment | +9 %, −1 % | +15 %, −1 % | +25 %, −1 % |
| 2000 | 2000 | 0 | 0 | enamel | −1 %, +1 % | −2 %, +1 % | −3 %, +1 % |
| 2000 | 2000 | 0 | 50 | enamel | 0 %, +1 % | −1 %, +1 % | −3 %, +1 % |
| 2000 | 2000 | 0 | 0 | dentine | +6 %, +1 % | +12 %, +1 % | +23 %, +1 % |
| 2000 | 2000 | 0 | 50 | dentine | +6 %, +1 % | +12 %, +1 % | +27 %, 0 % |
| 2000 | 2000 | 0 | 0 | sediment | +6 %, −1 % | +14 %, −1 % | +24 %, −2 % |
| 2000 | 2000 | 0 | 50 | sediment | +6 %, −1 % | +14 %, −1 % | +28 %, −2 % |

- **The one-group theory gives more dose from outside the enamel**, and less
  from the enamel's own uranium. The difference is smallest for U, larger
  for Th and largest for K, and inside the enamel it grows as it gets
  thinner. It comes from the simplifications of the theory (one energy for each
  emitter, electrons that move in two directions). Electrons of a single energy
  already show it: with 1000 µm of enamel, those from the dentine give 0.062
  with the theory and 0.035 with Geant4 at 0.3 MeV, 0.227 and 0.168 at 1 MeV, and
  0.255 and 0.276 at 2 MeV.
- **The curves agree with both simulations**: within 3 % with the whole teeth and within 1.5 % with DosiVox for U and Th.
- **⁴⁰K.** The spectrum of DosiVox has a mean energy of 0.51 MeV and that of the
  dose-rate tables 0.56 MeV, so part of the difference in K is not in the transport.

## Effect on the ages

- Typical teeth (0.6–1.5 mm of enamel, 5–100 µg/g of U in the dentine): 2 to
  5 % older with the curves.
- The 58 published ages of `PUBLISHED_FINDINGS.md`: the mean difference goes from
  −3.2 % to −0.3 %, and 51 of them are within 5 % instead of 44. The median
  change of the age is +2.9 % (0 to +9 %). Several of those studies attenuate the
  betas with the Monte Carlo factors of Marsh (1999), so this is the agreement to
  expect, and it explains the small offset noted there.

The one-group theory stays as the default, so that ages already calculated do
not change and the comparison with ROSY holds. The choice is written in the
reports.

## Checks of the simulations

- *Length of the steps.* Geant4 takes long steps with the electrons that
  cannot reach a boundary. That does not change the energy left in a layer, but
  it does change its profile inside: a first set of curves, calculated in a homogeneous
  medium, came out 5–8 % low. The curves of the package were made with steps of
  at most 2 % of the reach, and shorter ones below 0.2 MeV; with half that length
  they do not change within the statistical error (0.5–1 % per energy) from
  0.3 MeV up. Below 50 keV they have not fully converged, which has no
  effect here: those electrons reach a few µm.
- *Energy per decay.* The energies from Geant4's decay data agree with Adamiec &
  Aitken within 1–4 % for the main emitters, and ²²⁸Ac has 10 % more, from its
  conversion electrons. Three nearly pure beta emitters have another mean energy
  (⁴⁰K 5 % above, ²¹¹Pb and ²⁰⁷Tl 23 % below) and their spectra were scaled to
  that of the tables. Without scaling, the dose from the ⁴⁰K outside would be 5 % larger.
- *Limits of the curves.* Plane layers (see the next section); a boundary is treated as if the enamel behind it
  had no end, which makes up to 4 % of difference at 300 µm; and other
  compositions than silica and the default dentine enter only through their
  stopping power and attenuation. The teeth with half a millimetre of dentine
  decided how the layers in between are converted: with the ratio of stopping
  powers alone they differed by 4–6 %, and with that of the attenuation by 2 %.
- *DosiVox under a current Linux.* Its program was run with Geant4 10.1.1 compiled
  from source, stand-ins for the visualisation libraries (not used without a
  screen) and the low-energy data G4EMLOW 7.7.

## Curvature of the tooth

`geant4/curved_tooth.cc` repeats the simulation with cylinders: a core of
dentine, 1000 µm of enamel around it and sediment outside. Change of the beta
dose in the enamel with respect to a radius of 50 mm (practically plane), U
chain; Th and K give the same within 3 %:

| Outer radius (mm) | From the dentine | From the sediment | Its own | Rule: dentine, sediment |
|---|---|---|---|---|
| 10 | −5 % | +5 % | 0 % | −4 %, +4 % |
| 5 | −12 % | +10 % | 0 % | −10 %, +10 % |
| 3 | −23 % | +21 % | 0 % | −19 %, +19 % |

The rule is geometry: the betas that cross a surface of radius *r* spread over
the enamel, whose mean radius is *R*, so the dose of a plane tooth is multiplied by
*r/R*. It holds within 3 % down to 5 mm and within 6 % at 3 mm, and `ToothLayers(radius_mm=...)` applies it.

The two changes have opposite signs, so most ages hardly move: with 20 µg/g
of U in the dentine, 5 mm of radius make a tooth 0.4–0.9 % older. With 100 µg/g the
dentine decides: +3 to +7 % with 5 mm, and +5 to +14 % with 3 mm. Fragments of the
flat sides of large teeth need no correction; cusps of small teeth
rich in uranium do.

## Alphas beside a surface

`geant4/alpha_interface.cc` follows alphas of 4.2–8.8 MeV born in the
enamel, the dentine or silica beside a surface of the enamel. The table gives how
many µm of enamel at the full dose of the source are lost through the surface, or
received from beyond it:

| Alpha energy (MeV) | Range in enamel (µm): Geant4, EPRdating | Lost: Geant4, EPRdating | From silica | From dentine |
|---|---|---|---|---|
| 4.2 | 14.0, 13.8 | 1.90, 1.73 | 1.67, 1.63 | 1.57, 1.52 |
| 5.3 | 19.6, 19.3 | 2.33, 2.41 | 2.33, 2.28 | 2.20, 2.14 |
| 6.5 | 26.6, 26.1 | 3.41, 3.27 | 3.20, 3.10 | 3.01, 2.92 |
| 7.7 | 34.5, 33.9 | 4.06, 4.24 | 4.16, 4.03 | 3.93, 3.80 |

- **The ranges were 10–15 % short.** Up to version 0.4 they came from the Bethe formula,
  which does not hold for alphas below some 2 MeV. They now come from the
  stopping powers of the elements in Geant4, which follow ICRU Report 49
  (`geant4/alpha_stopping.cc`).
- **The escape model holds.** With those ranges its straight tracks give what the
  simulation gives within 4 % for the alphas that enter, and within 9 % (the
  statistical error) for those that leave.
- The model counts the length of the tracks, as the efficiency of the alphas does.
  By energy the exchange is 7–19 % larger, because what crosses the surface is
  the end of the track, where the alpha loses more energy per µm.
- None of this changes an age with the default options. With `alpha_escape=True` or
  `alpha_efficiency="energy"` the ages change by less than 1 %.
