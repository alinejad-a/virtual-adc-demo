# Pharmacology review of the model (2026-12-26)

Method: the source papers were read again against the code, each definition and parameter
was checked, and the model was re-run wherever a finding could change a number. This is an internal review, not a sign-off by a pharmacologist.
It is the list a pharmacologist should start from.

## Verdict

1. **One error, now corrected.** The payload called "no re-uptake" was not a physically consistent non-bystander payload.
   With consistent definitions the section-1 comparison is 91% against 59%, not 91% against 36%.
2. **The gap depends on the threshold.** At 500 nM the order reverses: 26% for the payload that re-enters cells,
   48% for the one that stays.
3. **The gap depends on the antibody's kinetics more than on anything else tested.** With published T-DM1 binding and
   processing rates over 7 days, 12 test regions give 99% against 95% at 120 nM.
4. **What survives every change:** a payload that stays in the cell ends up in fewer cells at higher concentration, a payload that
   spreads ends up in more cells at lower concentration, and for the payload that stays, regions are sorted by distance to vessels
   (Spearman -0.82 in section 1), not by how much target they carry (-0.03).
5. **No payload should be named after a real drug.** That has not changed.

## Findings

### 1. The non-bystander payload was mis-specified

- What the code did: `k_in = 0` with `k_out = 1e-4 /s`. The payload left the cell that released it with a 1.9 h half-life,
  could not enter any other cell, and was washed out.
- What the source model does: in [Burton 2019](https://doi.org/10.1208/s12248-019-0390-2), cells that hold a no-bystander payload
  do not release it (its Figure 1). That is `k_out = 0`.
- What is published for the T-DM1 payload: the T-DM1 model of [Menezes 2020](https://doi.org/10.1208/s12248-019-0391-1), the source of the
  120 nM threshold, loses cytotoxin from the cell at 3.94e-5 /s (4.9 h half-life, an estimated value, its Table II).
  [Maass 2016](https://doi.org/10.1208/s12248-016-9892-3) (not read in full) reports a measured efflux half-life of 44 to 73 h in three
  HER2-high cell lines. [Ogitani 2016](https://doi.org/10.1111/cas.12966) measured a Log D of 0.2 for that payload against 2.3 for DXd and saw no
  bystander killing with T-DM1; [Khera 2022](https://doi.org/10.1158/1535-7163.MCT-21-0580) saw none in spheroids.
- So the first version lost payload 2.5 times faster than the fastest published rate and about 30 times faster than the measured one.

Re-run on every region of both sections (same antibody settings, 72 h, share of tumour cells at or above the threshold):

| payload | section 1, 120 nM | section 1, 500 nM | section 2, 120 nM | section 2, 500 nM | section 1, Spearman of region reach with vessel distance |
|---|---|---|---|---|---|
| re-enters cells (bystander) | 91% | 26% | 98% | 68% | +0.17 |
| stays in the cell | 59% | 48% | 79% | 73% | -0.82 |
| lost with a 58 h half-life, no re-entry | 56% | 44% | 77% | 71% | -0.82 |
| lost with a 4.9 h half-life, no re-entry | 44% | 30% | 71% | 63% | -0.80 |
| lost with a 1.9 h half-life, no re-entry (first version) | 36% | 22% | 67% | 51% | -0.79 |

The re-run reproduces the earlier numbers for the two payloads it shares with the first run (largest difference 1e-16).
Action: the page, carousel, README and report now compare "re-enters cells" with "stays in the cell". All four loss rates stay
selectable on the page.

### 2. The threshold decides who is ahead

120 nM is a cell-kill level estimated for DM1 inside the cell, within a T-DM1 model. Applying it to a payload that re-enters cells is an
assumption, because potency differs between payload classes. At 500 nM the payload that stays in the cell is ahead in
109 of 112 regions of section 1 and 43 of 71 of section 2. The page's threshold slider shows this.
The model reports peak concentration. Cell kill depends on how long a concentration is held and on binding to the payload's own target; neither is modelled.

### 3. Antibody kinetics and the time window

The runs use the source paper's generic rate constants. They differ from the published T-DM1 set:

| | used here (Burton 2019, Table III) | T-DM1 (Menezes 2020, Table II) |
|---|---|---|
| binding rate | 2e-4 /(nM s) | 7.1e-4 /(nM s) |
| dissociation rate | 1e-5 /s | 3.5e-4 /s |
| internalisation | 1e-4 /s (1.9 h half-life) | 3.3e-5 /s (5.8 h) |
| degradation in the cell | 1e-4 /s (1.9 h) | 8e-6 /s (24 h) |
| plasma second-phase half-life | 60 h, shortened in the paper to save computing time | not taken from this paper; 150 h used in the test below |

Twelve regions of section 1 (5,760 tumour cells), share at or above the threshold:

| payload | 120 nM: 72 h as run | 120 nM: 7 days, 150 h | 120 nM: 7 days, 150 h, T-DM1 rates | 500 nM: 72 h as run | 500 nM: 7 days, 150 h | 500 nM: 7 days, 150 h, T-DM1 rates |
|---|---|---|---|---|---|---|
| re-enters cells (bystander) | 91% | 96% | 99% | 31% | 32% | 57% |
| stays in the cell | 69% | 75% | 95% | 56% | 64% | 90% |
| lost with a 58 h half-life, no re-entry | 65% | 69% | 93% | 52% | 56% | 85% |
| lost with a 4.9 h half-life, no re-entry | 51% | 52% | 80% | 36% | 37% | 60% |
| lost with a 1.9 h half-life, no re-entry (first version) | 43% | 44% | 68% | 26% | 28% | 42% |

Slower internalisation and weaker binding let the antibody travel further before it is consumed, and seven days give it time. Under
these settings a payload that stays in the cell reaches nearly as many cells at 120 nM as one that spreads, and far more at 500 nM.
The region order for the payload that stays is kept (Spearman 0.97 and 0.88 against the 72 h run). Not done: this setting on all
regions (about 2.5 hours of computing), and a check of the 150 h half-life against a measured T-DM1 plasma curve.

### 4. Drug-to-antibody ratio

Payload concentration scales exactly with the ratio in this model, so other ratios can be read off the same runs. Section 1, 120 nM:

| payload | ratio 3.5 (T-DM1, Menezes 2020) | ratio 4 (as run) | ratio 8 (DS-8201a is 7 to 8, Ogitani 2016) |
|---|---|---|---|
| re-enters cells (bystander) | 81% | 91% | 100% |
| stays in the cell | 58% | 59% | 64% |
| lost with a 4.9 h half-life, no re-entry | 42% | 44% | 50% |

### 5. The bystander payload is generic

Its entry and exit rates and diffusivity are the source paper's "typical" values, not those of DXd or MMAE. Khera 2022 summarise payload
behaviour by the ratio of cell uptake to diffusion, Da = k_in R^2 (1 - e) / (4 D e), and report that values between 1 and 3 distribute best
while values below 1 wash out before uptake. With the model's k_in, e = 0.4, a 75 um radius, and the model's diffusivity taken as their effective diffusivity, the three diffusivities used here give
2.1 (D = 1), 0.21 (D = 10, the reference payload) and 0.02 (D = 100). The reference payload therefore sits in the wash-out regime, and
the model's ranking of the three (99.9%, 91%, 43% reached in section 1) follows that ratio. Khera 2022 also show that permeability alone does not
predict bystander killing, which is one more reason not to map these variants onto named payloads.

### 6. Dose and plasma level

5 mg/kg is close to the labelled 5.4 mg/kg of trastuzumab deruxtecan in breast cancer ([DailyMed label](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=7e67e73e-ddf4-4e4d-8b50-09d7514910b6)).
The conversion of 139 nM per mg/kg assumes a mouse's central volume. One dose only; no repeated cycles.

### 7. What the model leaves out and no parameter can fix

- Binding of the payload to its own target inside the cell, and potency.
- Active efflux pumps.
- Release of payload outside cells and loss of payload from the antibody in plasma (the ratio is held constant here).
- Uptake of the conjugate by non-tumour cells such as macrophages.
- Cell death, which changes the tissue while the drug is still arriving.
- Protein-level target heterogeneity: RNA counts stand in for surface protein.

## What a pharmacologist should check next

1. Whether the T-DM1 parameter set with the "lost with a 4.9 h half-life" payload reproduces the measured T-DM1 distribution around
   vessels in [Cilliers 2016](https://doi.org/10.1208/s12248-016-9940-z). That would be the first comparison of this model with a measurement.
2. Which threshold and which exposure measure fit a payload that re-enters cells.
3. The plasma curve to use for a human-relevant run.

Tables: `results/sample1_erbb2_review_regions.csv`, `results/sample2_erbb2_review_regions.csv`, `results/sample1_erbb2_review_summary.csv`,
`results/sample2_erbb2_review_summary.csv`, `results/sample1_erbb2_review_sensitivity.csv`.
