# Clays: published dose rates and ages

`ClaySample` against Allard et al. (2018, *Chemical Geology* 479, 136; kaolinites
JIC and ARIX2 of the Amazon) and Allard et al. (2025, *American Journal of
Science*, article 130891; the same two samples again and Lussagnet, a clay
with 70 % of quartz grains). Inputs and published results:
`clays/published.json`; test: `test_published_clays.py`.

Dose rates in Gy/ka, ages in Ma:

| Case | published | EPRdating | age, published | EPRdating |
|---|---|---|---|---|
| JIC, closed system (2018) | 55.65 | 55.64 | 7.2 | 7.15 |
| JIC, all radon lost (2018) | 23.85 | 23.70 | 16.7 | 16.8 |
| ARIX2, closed system (2018) | 36.83 | 36.91 | 1.7 | 1.73 |
| ARIX2, all radon lost (2018) | 16.02 | 15.97 | 4.0 | 4.01 |
| JIC, thorium in the clay (2025) | 55.79 | 55.64 | 6.0 | 6.00 |
| JIC, thorium in coarse minerals (2025) | 37.12 | 37.00 | 9.0 | 9.03 |
| ARIX2, thorium in the clay (2025) | 41.06 | 40.60 | 1.14 | 1.16 |
| ARIX2, thorium in coarse minerals (2025) | 36.75 | 36.75 | 1.28 | 1.28 |
| Lussagnet, thorium in the clay (2025) | 9.60 | 9.46 | 16.1 | 16.4 |
| Lussagnet, thorium in coarse minerals (2025) | 3.55 | 3.46 | 43.6 | 44.9 |

Conventions of those papers: contents per dry mass, water as mass of water
over dry mass, the whole alpha dose with k = 1 (He⁺ irradiation), uranium
and thorium constant in time. Their decay, which `ClaySample` takes into
account by default, lowers these ages by less than 1 %.

What the comparison covers and what it does not:

- The closed and the open system bracket the effect of radon; "all radon
  lost" also removes ²²⁰Rn from the thorium chain.
- The concentration of the alpha dose by quartz grains is checked by one
  sample only (Lussagnet, within 3 %).
- The oldest sample of the 2025 paper (Meta-1, a weathering profile of some
  hundreds of Ma) is not in the table: the part of its thorium inside the clay
  was not found in the paper, and the dose rate changes by 30 % with it.
- De is taken from the papers; the reading of clay spectra and their dose
  response has not been compared with another laboratory.
