# Virtual ADC: results (2026-12-25)

Every number here is a simulation. Nothing is validated against patient outcomes.

## Read this first: corrections of 2026-12-26

A pharmacology review of the model (`PHARMACOLOGY_REVIEW.md`) and a check of the vessel calls against the tissue image changed what can be claimed.

- **The second payload was mis-specified.** Wherever this report says "no re-uptake" or "without re-uptake" it means a payload that leaves its
  cell with a 1.9 h half-life and cannot enter another. A consistent non-bystander payload stays in the cell. With that definition section 1
  gives 91% against 59% at 120 nM (section 2: 98% against 79%), not 91% against 36%.
- **At 500 nM the order reverses:** 26% against 48% in section 1.
- **The gap depends on the antibody's kinetics.** With published T-DM1 binding and processing rates over 7 days, 12 test regions give
  99% against 95% at 120 nM, where the settings used elsewhere in this report give 91% against 69% for those regions.
- **What holds:** for the payload that stays in the cell, region reach follows distance to vessels (Spearman -0.82 in section 1,
  -0.26 in section 2) and not target transcripts per cell (-0.03 and -0.10). Region (13, 6) of section 1, where
  all 633 tumour cells carry the target, gives 100% against 17%.
- **Vessel calls were read against the H&E image.** Of 40 called vessels a vessel was visible at 13, absent at 11 and unclear at 16;
  of 40 control positions, 1, 32 and 7. Details are in the section on later checks.

## Real tissue: two HER2-positive breast tumour sections

Data: 10x Xenium FFPE human breast cancer, samples 1 and 2 (Janesick et al. 2023), cell tables and count matrices from
Zenodo record 18149456 (CC BY 4.0). Section 1: 167,780 cells, 112 regions of 500 um, 59,094 tumour cells.
Section 2: 142,272 cells, 71 regions, 12,184 tumour cells. Target ERBB2, 5 mg/kg, positive tumour cells averaging
1e6 receptors, parameters of [Burton 2019](https://doi.org/10.1208/s12248-019-0390-2).

![Regions of both sections](results/section_regions.png)

- **Same tumour, same target, two payloads.** In section 1, 91% of tumour cells reach 120 nM with a payload that
  re-enters cells (diffusivity 10 um2/s) and 36% with the first-version payload that leaves its cell in about 2 hours and
  does not re-enter. Section 2: 98% and 67%. With a payload that stays in the cell the figures are 59% and 79% (see the corrections above).
- **A presence-based view cannot separate the regions.** Every tumour cell is ERBB2-positive in 56 of 112 regions of section 1,
  and the fixed-radius coverage (25 um) is at least 0.99 in 49 of the other 56.
- **The model separates them.** Without re-uptake, reach runs from 0% to 90% across the regions of section 1
  (median 34%), and from 0% to 90% among the 56 regions where every tumour cell is positive.
- **Reach follows delivery, not target level.** Spearman with distance to vessels is -0.79 in section 1 and -0.28 in section 2;
  with ERBB2 transcripts per cell, -0.03 and -0.39. Regions of one tumour are not independent, so these are descriptive.
- **Example.** Region (13, 6) of section 1: 633 tumour cells, all ERBB2-positive, so tied first by presence with 55 others.
  The model ranks it 107 of 112: 9% of its tumour cells reach 120 nM without re-uptake, 100% with it. Its tumour cells sit a
  median 113 um from a vessel, against 55 um for the median region.

### Second target: TACSTD2 (TROP2), section 1

TACSTD2 leaves enough target-negative tumour cells for the fixed-radius score to be defined in 49 regions
(20 to 168 negative cells each), so here the two measures can be compared directly.

- The fixed-radius coverage is saturated: median 1.00 at 25 um, at least 0.90 in 90% of regions, and exactly 1.00 in 25 of 49.
- The model's payload in those same negative cells spans a factor of 5 across regions
  (98 to 521 nM, diffusivity 10 um2/s).
- The two do not agree: Spearman -0.21 (p 0.14). The model's value follows distance to vessels (+0.70).
- Largest disagreement: region (0, 6), 63 negative tumour cells, tied first of 49 by coverage (1.00, with 24 others) and 49 by the model
  (98 nM). Its tumour cells carry 3.5 TACSTD2 transcripts each, against 4.6 for the median region.

### Sensitivity (12 regions of section 1, ERBB2)

| variant | regions | no re-uptake, share >=120 nM | with re-uptake (D10), share >=120 nM | region order kept (Spearman with base) | range across regions, no re-uptake |
|---|---|---|---|---|---|
| base: 5 mg/kg, 1e6 receptors, radius 8 um | 12 | 0.426 | 0.905 | 1.0 | 0.17 to 0.72 |
| dose 1 mg/kg | 12 | 0.167 | 0.189 | 0.86 | 0.04 to 0.35 |
| dose 10 mg/kg | 12 | 0.595 | 1.0 | 0.99 | 0.26 to 0.89 |
| antigen 3e5 receptors | 12 | 0.779 | 1.0 | 0.92 | 0.38 to 0.99 |
| vessel radius 4 um | 12 | 0.278 | 0.547 | 0.97 | 0.10 to 0.54 |

The pooled share moves with every assumption, but the region order is largely kept (Spearman 0.86 to 0.99).

### Checks on the inputs

- **Vessel calls.** A first, looser endothelial rule called 21,465 cells; the published cell-type annotation shipped with the
  data shows those were mostly other cell types. The stricter rule used here calls 8,212 cells, 90% of them in one published
  cluster labelled Adipocytes whose mean endothelial-marker count is 29.7 transcripts per cell, far above any other cluster;
  that cluster's label looks mistaken, and these are the section's endothelial cells. Vessel density falls from 269 to 99 per mm2.
  Under the looser rule the section-1 pooled shares were 96% and 51% instead of 91% and 36%, and the region order
  changed (Spearman 0.68). This is the largest single source of uncertainty here.
- **Tumour calls.** Of the marker rule's tumour calls that carry a published label, 92% are labelled Cancer or DCIS.
- **Dose conversion.** Fitting the paper's nine published saturation values gives 75 nM per mg/kg at 6 hours, within 3% on
  average; the 139 nM per mg/kg used in the runs reproduces them at 48 hours within 6%. Both are consistent with the paper,
  so absolute concentrations should be read as a range, not a number.

Per-region numbers: `results/sample1_erbb2_regions.csv`, `results/sample2_erbb2_regions.csv`, `results/sample1_tacstd2_regions.csv`.
Sensitivity: `results/sample1_erbb2_sensitivity.csv`. The earlier run with the looser vessel calls is kept as
`results/sample1_erbb2_regions_loose_vessels.csv`. First run on a 450 um crop of a third tumour: `results/crop_first_run.csv`.

## Synthetic tissue: planted-pattern test

A planted-pattern test: one synthetic 450 um square with 1,559 cells and 11 vessels; the same 468 target-positive
   cells (30%) placed in four arrangements; 5 mg/kg; three payload diffusivities.



![Planted patterns](results/planted_patterns.png)

Rows: target map; simulated peak payload per cell for payload diffusivity 1 and 100 um2/s.

| Arrangement | Fixed-radius coverage (25 um) | Median peak payload in negative cells, nM, D=1 | D=10 | D=100 | Share of payload washed out, D=1 | ADC taken up, relative |
|---|---|---|---|---|---|---|
| scattered | 1.00 | 726 | 141 | 54 | 0.81 | 1.000 |
| clustered | 0.24 | 506 | 118 | 51 | 0.81 | 0.994 |
| far from vessels | 0.37 | 1015 | 176 | 58 | 0.68 | 0.992 |
| next to vessels | 0.44 | 416 | 96 | 49 | 0.88 | 1.002 |

- The fixed-radius score orders the arrangements scattered, next to vessels, far from vessels, clustered.
- The model orders them, by payload reaching target-negative cells, far from vessels, scattered, clustered,
  next to vessels. The order is the same for all three diffusivities.
- The arrangement the fixed-radius score puts second, the model puts last. The model's reason: payload released
  beside a vessel is washed into blood (88% against 68% in the far-from-vessels arrangement, at D=1).
- ADC uptake was the same in all four arrangements (within 1%), because delivery is limited by the vessel wall,
  not by where the positive cells sit.
- Negative cells more than 50 um from any positive cell still received payload in the model
  (median 380 nM in the clustered arrangement at D=1); a 50 um radius counts them as uncovered.

Per-arrangement numbers are in `results/planted_patterns.csv` and `results/planted_patterns_payload_sweep.csv`.


## Later checks (2026-12-26)

### Does the score-versus-model disagreement repeat on section 2?

Not shown either way. Section 2 has too few target-negative tumour cells to test it.

- TACSTD2, section 2, same settings as section 1: only 6 regions hold at least 20 target-negative tumour cells
  (25 to 67 each). Fixed-radius coverage runs 0.45 to 0.94 (median 0.73) and reaches 1.00 in none of them.
  The model's median payload in those cells runs 30 to 2541 nM. Spearman of coverage with the model is +0.77
  (p 0.07): the two agree in direction, on 6 points.
- ERBB2-negative tumour cells, section 2, from the existing run: 16 regions hold at least 10 of them (5 hold at least 20).
  Coverage runs 0.25 to 1.00 (median 0.76), the model 55 to 1318 nM. Spearman of coverage with the model is -0.07 (p 0.80);
  of vessel distance with the model, +0.61 (p 0.01).
- Reading: in section 1 the score could not rank regions because it sat at exactly 1.00 in 25 of 49. Where it
  is not saturated (section 2, TACSTD2) it points the same way as the model. The supportable statement is that a
  fixed-radius score stops separating regions once nearly every negative cell has a positive neighbour, not that it is wrong.

Per-region numbers are in `results/sample2_tacstd2_regions.csv` and `results/sample2_erbb2_negative_cells.csv`.

### Vessel calls

When this part was written the tissue image had not been checked, because the H&E image of section 1 could not be fetched
from the 10x Genomics file host at the time. A public copy was found later; that check is described after the two items below.

- Indirect check from the transcripts, section 1. A cell with at least 3 transcripts of ACTA2, MYH11 or PDGFRB
  (smooth muscle and pericyte markers) lies within 15 um of 66% of the 8,212 called endothelial cells, against 43% of
  other non-tumour cells and 41% of tumour cells. This supports the calls as a group and says nothing about any one of them.
- Of the 4,057 vessels, 62% come from a single called cell, 18% from two and 20% from three or more (largest 41 cells).
- `results/vessel_check_sheet.csv` lists 80 positions in the instrument's own coordinates, in shuffled order: 40 called
  vessels and 40 cells more than 60 um from any called vessel. Someone who can open the section's H&E image in
  Xenium Explorer can mark each position yes, no or unsure without knowing which is which; `results/vessel_check_key.csv` holds the answer.

### Vessel calls against the H&E image

A public tile archive of the section's H&E image (Zenodo records 10854568 and 15649152, CC BY 4.0, from the cartloader project of Kang and
colleagues) was matched to the cell coordinates: stain darkness and cell density correlate at 0.53 in one orientation and 0.03 in the other,
and in ten windows across the section the remaining offset was at most 3.6 um. The 80 positions of `results/vessel_check_sheet.csv` were then
cut out at 0.3 um per pixel (64 um patches) and read before the key was opened.

| | vessel seen | unsure | no vessel |
|---|---|---|---|
| 40 called vessels | 13 | 16 | 11 |
| 40 control positions, more than 60 um from any called vessel | 1 | 7 | 32 |

- The calls are enriched for visible vessels (Fisher exact p 0.0007 for "seen" against the rest), so the rule finds vessels.
- About a quarter of the called positions show no vessel; two of those eleven patches were out of focus. Removing false vessels would
  lengthen distances and lower reach for every payload.
- One control shows a vessel and seven are unclear, so some vessels are missed. Adding them would raise reach in the regions now ranked lowest.
- Vessels made of one called cell were read no differently from larger ones (8 seen, 9 unsure, 8 absent of 25).
- The reader was not a pathologist, and small capillaries are hard to see on H&E without an endothelial stain.
  The control positions include tumour nests, which are easy to tell from stroma, so the contrast with controls overstates how well single calls were confirmed.
  The patches are in `results/vessel_check_patches_1.png` to `_4.png` for a second reader; the reading and the key are in `results/vessel_check_scored.csv`.

### Interactive page

`docs/index.html` with `docs/data.js` shows both sections for any two of the four payloads, with a threshold that can be
moved and a per-cell view of every region. `export_demo.py` builds the data file from the saved region runs. At 120 nM
the page's region shares equal those in the region tables (largest difference 1e-16 on section 2; on section 1 the
export check counted 8 cells without a grid voxel differently, 0.002 at most, and the page counts them as the tables do).


## What this does not show

- Two sections of two tumours. Regions of one tumour are not independent samples, and no outcome data exist for them here.
- Vessels are called from RNA and merged into points; no vessel was checked against the image, and each is taken as
  perpendicular to the section with an 8 um radius. Halving that radius cuts the pooled share by about a third.
- 120 nM is a kill threshold calibrated for DM1 in one xenograft model ([Menezes 2020](https://doi.org/10.1208/s12248-019-0391-1)); other payloads differ.
- RNA stands in for surface protein, and the antigen scale is an assumption. The section is 2D. Peak concentration is not cell kill.
- Parameters are from mouse xenograft models and one paper's choices; no payload here is a named drug.

Coverage: the three source papers were read as PubMed Central full text through a connector, which can lose
superscripts and symbols, so each parameter value should be checked against the paper before it is reused.
The supplement of Burton 2019 (vessel-wall treatment, dose-to-plasma conversion) was not read.
