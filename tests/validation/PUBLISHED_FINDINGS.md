# Recomputing published ESR tooth ages

DRAC (Durcan et al. 2015) was validated by recomputing dose rates from
published studies. The same is done here for ESR dating of tooth enamel.
Published inputs are transcribed and fed to EPRdating, and the result is
compared with the published age. The inputs are translated with the
conventions of the program each study used (DATA, USESR or ROSY), since the
aim is to show that EPRdating reproduces the published calculation.

## Data

`published/*.json` holds one file per study, in the format of
`published/SCHEMA.md`. Each file records:

- the inputs, with their errors;
- the published dose rates, p values and ages;
- the conventions the paper states;
- the provenance (table and page) of every sample.

The tables were transcribed from open-access papers, supplements and
reports, and each table was read twice. A separate check re-read the key
values from the original sources without seeing the transcription. It found
no copy errors in the numbers, but it did correct some of the context:

- the side each removed thickness belongs to;
- that the thickness is the initial one;
- the cementum geometry of one Khok Sung tooth;
- a cosmic dose rate given only in the text.

**Complete studies, 58 published ages:**

| Study | Program | Ages | Site |
|---|---|---|---|
| Richard et al. 2023 | DATA | 4 EU | Lovedale, South Africa |
| Duval et al. 2019 | DATA (cited; not named) | 5 US-ESR + 11 CS-US | Khok Sung, Thailand |
| Bahain et al. 2020, CENIEH-RSES set | DATA (as given) | 2 US + 2 CS-US | Tourville, France |
| Falguères et al. 2025 | DATA | 7 US | Fumane, Italy |
| Bahain et al. 2020, MNHN set | USESR (US), DATA (CS-US) | 5 US + 5 CS-US | Tourville, France |
| Dirks et al. 2017 | USESR | 12 US (4 teeth, 2 laboratories, 2 radon scenarios) | Rising Star, South Africa |
| Rizal et al. 2020 | USESR | 3 US | Ngandong, Indonesia |
| Duval & Zhao 2021 | USESR | 2 US | Olieboomspoort, South Africa |
| Carvajal, Montes & Almanza 2011 | ROSY | EU = LU (external dose only) | Aguazuque, Colombia |

**Set apart, and why:**

- **Khok Sung US-ESR, 9 ages** with late dentine uptake: the published
  dentine p does not give back the measured dentine 230Th/234U (see below).
- **Tourville MNHN, TVL 929(a):** the dentine U in the table (3.046 ppm)
  does not give the published Dβ, which corresponds to about 15–20 ppm.
- **Tourville CENIEH, T2:** no solution at the nominal inputs. The published
  p is −0.93 in both tissues, at the closed-system bound; with uncertain
  inputs, `age_mc` would flag it as marginal.
- **Yu et al. 2024:** the published inputs are not enough to reproduce the
  ages (D_E over the total dose rate gives 3013 ka, against 3264 ka; the
  text and the tables give different water contents).
- **Seven ROSY studies** (Kinoshita et al. 2008, 2011, 2014; Ribeiro et al.
  2013, 2021; Oliveira et al. 2010; Kerber et al. 2011; Qi et al. 2018):
  they give no enamel thickness. Several also lack water, k or 234U/238U,
  or have enamel U below detection. ROSY's one-group beta attenuation
  cannot be recomputed without the thickness. The reason for each is
  recorded in its file (`benchmark_reason`).
- **AU-ESR ages** (4, Fumane) are compared apart, since the paper does not
  name the program that calculated them (section 6).
- **Ages combined over laboratories** (Rising Star) and minimum ages are not
  compared.
- **Not reachable here:** Jebel Irhoud, Lida Ajer, Misliya, Mala Balanica,
  Callabonna, the Laos molar and El Mnasra. Their supplements were images,
  .doc files, or blocked.

## Conventions applied

- **DATA and USESR:** one beta attenuation factor for the U chain
  (`beta_by_segment=False`). Water is per wet mass, which is DATA's input.
- **ROSY:** beta attenuated per segment, water per dry mass.
- **Conversion factors** as stated in each paper; Adamiec & Aitken (1998)
  when not stated.
- **Dentine of unstated thickness** is thick (5 mm), as DATA assumes.
- **Removed thicknesses** go on the side the paper names. When the paper
  numbers the sides without naming them, side 1 is taken as the outer one.
- **Thickness:** the printed enamel thickness is the initial one, as all the
  checked papers state.
- **Radon loss:**
  - in the sediment, as a 226Ra deficit;
  - per tissue from 222Rn/230Th (Tourville MNHN);
  - none in DATA's US-ESR, which ignores it.
- **234U/238U:**
  - US-ESR and CS-US use the measured ratios.
  - DATA's EU/LU ages computed in its U-series screen use the measured ratio
    taken back to the initial one over each tissue's closed-system U-series
    age. This was found with the DATA harness and is tested in
    `test_data_useries.py`.
- **Gamma and cosmic:** where a paper gives no separate values, its
  published gamma+cosmic dose rate (or sediment beta+gamma+cosmic for
  Fumane) is used as an input. That component is then not recomputed.

## Results

![EPRdating vs published ages](../../docs/img/published_ages.png)

| | |
|---|---|
| Ages compared | 58, from 9 studies (DATA 29, USESR 27, ROSY 2), 3 ka – 720 ka |
| EPRdating − published | −9.5 to +3.4 %, mean −3.2 % |
| Within 5 % | 44 of 58 |
| Within the published 1σ | 56 of 58. The two exceptions are just outside: −6.7 % against ±5 %, and −9.5 % against ±9 %. |

| Study | Program | EPRdating − published |
|---|---|---|
| Lovedale | DATA, EU | −3.6 to −0.9 % |
| Khok Sung, CS-US and US-ESR | DATA | −5.8 to +0.6 % (mean −2.2 %) |
| Tourville CENIEH | DATA | −3.8 to −3.2 % |
| Fumane | DATA | −9.5 to −0.1 % (mean −6.5 %) |
| Tourville MNHN | USESR / DATA | −6.7 to +3.0 % (mean −3.0 %) |
| Rising Star | USESR | −7.5 to −1.3 % (mean −4.3 %) |
| Ngandong | USESR | −6.4 to −3.1 % |
| Olieboomspoort | USESR | −0.8 % |
| Aguazuque | ROSY, external only | +3.4 % |

## Findings

### 1. A small systematic offset from the beta doses

EPRdating's ages are on average 3 % younger. The published dose-rate
components show where the difference comes from:

- **Internal dose and gamma:**
  - Lovedale (DATA): internal −1 to −2 %.
  - Aguazuque (ROSY): gamma −2 %.
  - USESR studies: EPRdating's internal dose is higher, +1 to +21 %
    (+9 to +15 % at Ngandong).
- **Beta doses are higher in EPRdating:**
  - **Dentine beta** is 3–5 % higher at Lovedale (DATA), 7–15 % at
    Ngandong, 13–43 % at Fumane and 19–49 % at Rising Star.
  - **Sediment beta** is about 10 % higher. This matches the synthetic DATA
    comparison (`DATA_FINDINGS.md`), where the difference comes mostly from
    40K, and the USESR comparison (`USESR_FINDINGS.md`).

The one-group factors were themselves checked against ROSY 2.0 within 2–5 %.
These differences therefore reflect how each program attenuates beta rays.

### 2. Late dentine uptake at Khok Sung

Duval et al. (2019) give p values for every tissue. Putting their published
age and p back into the U-series equations shows two things:

- **Every enamel p** gives back the measured 230Th/234U within ±0.003.
- **The dentine p** of the nine US-ESR ages where the dentine is much
  younger than the enamel (dentine 230Th/234U 0.12–0.13 against enamel
  0.35–0.48) gives a ratio of 0.22–0.45. For the tooth whose dentine is not
  late (3548) it gives back the measured ratio.

The synthetic cases with late dentine uptake behave in the same way
(`DATA_FINDINGS.md`). These nine ages are therefore not part of the
comparison. The CS-US ages of the same teeth, which do not depend on p,
agree within 2 %.

### 3. Radon loss in the sediment

Rising Star gives two scenarios: 80 % radon loss in the sediment, and none.
The two scenarios bracket the comparison, with the sediment beta behaving as
follows:

| Scenario | EPRdating vs published sediment beta |
|---|---|
| No radon loss | −2 to +10 % |
| 80 % radon loss | +9 to +28 % |

Going from no loss to 80 % loss, EPRdating's sediment beta falls by about
10 % and the published USESR value by about 23 %. EPRdating applies the loss
to 226Ra and its daughters, about 59 % of the U-chain beta. The published
drop corresponds instead to removing 80 % of all the U-chain beta.

### 4. Aguazuque (ROSY)

The tooth's U was not measured and is taken as zero, so only the external
dose is compared:

- **Gamma:** 340 µGy/a against 347 µGy/a published.
- **Cosmic:** as given.
- **Sediment beta:** 33 µGy/a against 47 µGy/a. The published value
  corresponds to a sediment attenuation factor of 0.144. One-group theory
  gives that factor for enamel about 0.95 mm thick, not 1.4 mm.
- **Age:** +3.4 %.

As in the published calculation, the soil potassium is kept at zero
contribution.

### 5. What a paper must give for its ages to be recomputable

Only 9 of the 18 studies collected could be recomputed. To recompute a
tooth age, a paper must give:

- the D_E;
- U, and for US-ESR the 234U/238U and 230Th/234U, of each tissue;
- the initial enamel thickness and the thickness removed from each side,
  naming which side;
- the geometry (which tissue or sediment is on each side);
- the sediment U/Th/K and water content, stating whether the water is per
  wet or dry mass;
- the gamma and cosmic dose rates separately;
- the radon loss;
- the program and its conversion factors.

The enamel thickness and the basis of the water content are the inputs most
often missing. An open program that records every input
with the age, such as EPRdating's per-sample JSON, removes this problem.

## Files

| File | Content |
|---|---|
| `published/` | study files and the format |
| `published_cases.py` | conventions and recomputation |
| `test_published_ages.py` | tests |
| `tools/plot_published_ages.py` | figure |

### 6. AU-ESR ages

The AU model (Shao et al. 2012) is compared in two steps.

**The parameter n.** At the published age, *n* only depends on the measured
234U/238U and 230Th/234U:

| Tooth | Age (ka) | Tissue | Published n (1/ka) | EPRdating |
|---|---|---|---|---|
| Fumane FU0006 | 134 | dentine | −0.0108 ± 0.0006 | −0.0110 |
| Fumane FU0009 | 104 | enamel | −0.0121 ± 0.0144 | −0.0149 |
| Fumane FU0009 | 104 | dentine | −0.0058 ± 0.0091 | −0.0157 |
| Fumane FU9623 | 186 | enamel | −0.0082 ± 0.0009 | −0.0085 |
| Fumane FU9623 | 186 | dentine | −0.0061 ± 0.0010 | −0.0061 |
| Fumane FU9624 | 152 | enamel | −0.0094 ± 0.0007 | −0.0104 |
| Fumane FU9624 | 152 | dentine | −0.0094 ± 0.0008 | −0.0094 |
| Isoletta ISOL1401 (Pereira et al. 2018) | 370 | enamel | −0.0031 ± 0.0004 | −0.0031 |

The dentine of ISOL1401 follows the US model, with p = −0.578 ± 0.063
published and −0.587 calculated. The copy of that paper that was read does not
show the minus signs of its two parameters; the measured ratios only allow
negative values.

**The age.** In Fumane, with the factors of Guérin et al. (2011):

| Tooth | Model | Published (ka) | EPRdating (ka) | Difference |
|---|---|---|---|---|
| FU0006 | US in the enamel, AU in the dentine | 134 ± 9 | 121.9 | −9.0 % |
| FU0009 | AU | 104 ± 41 | 107.4 | +3.3 % |
| FU9623 | AU | 186 ± 17 | 165.9 | −10.8 % |
| FU9624 | AU | 152 ± 14 | 139.1 | −8.5 % |

The mean, −6.3 %, is that of the seven US-ESR ages of the same study (−6.5 %).
It comes from the dentine and internal doses, which EPRdating finds higher:
the radon lost by the tissues was measured but is not printed, so it is not
corrected here, and the one-group beta factors add their part (section 1).
