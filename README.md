# Same tumour, same target, two payloads: working demo

An antibody-drug conjugate (ADC) carries a payload to cells that display its target. This demo runs a published
transport model for ADCs on the real cell positions of public spatial transcriptomics sections and asks one question:
with the antibody, the dose and the tissue held fixed, how much does the payload's behaviour change which tumour cells are reached?

**Live demo:** https://alinejad-a.github.io/virtual-adc-demo/

[![In simulation, a payload that re-enters cells reaches 91% of the tumour cells of one tissue section, and a payload that stays in the cell reaches 59%](docs/preview.png)](https://alinejad-a.github.io/virtual-adc-demo/)

Built by Alireza Alinejad. Companion to [target-dossier-demo](https://github.com/alinejad-a/target-dossier-demo).

Everything here is simulation. Nothing is measured drug, and no payload is fitted to a named molecule.

## What it demonstrates

| Decision | In this demo |
|---|---|
| Borrow the science, build the engine | equations and rate constants come from one published paper; the solver that runs them on a tissue map, and its tests, are new |
| Verify before use | the solver was tested against an exact solution, for mass balance and for convergence in time step and grid before it touched tissue |
| Real geometry | one antigen value per cell and vessels placed from the data, on 183 regions of two sections, not an idealised cylinder |
| Review your own headline | a review of the model against its sources found the first headline number wrong; the correction and its cause are in the repository |
| Say what moves the answer | every assumption that was varied is reported with its effect, including the ones that shrink the result |
| Check the inputs | vessel calls were read blind against the tissue image, and the counts are reported as they came out |

## Results in short

Share of tumour cells whose peak payload concentration reaches the threshold in the 72 hours after one 5 mg/kg dose:

| Section | Tumour cells | Regions | Threshold | Payload that re-enters cells | Payload that stays in the cell |
|---|---|---|---|---|---|
| 1 | 59,094 | 112 | 120 nM | 91% | 59% |
| 1 | | | 500 nM | 26% | 48% |
| 2 | 12,184 | 71 | 120 nM | 98% | 79% |
| 2 | | | 500 nM | 68% | 73% |

- **A payload that spreads reaches more cells with less in each. A payload that stays reaches fewer cells with more in each.**
  Which one is ahead depends on the threshold.
- **For the payload that stays, distance from vessels sorts the regions, not the amount of target.** In section 1 the rank correlation of
  region reach is -0.82 with distance to the nearest vessel and -0.03 with target transcripts per cell. In region (13, 6) all 633 tumour
  cells carry the target; reach is 100% for one payload and 17% for the other.
- **The first headline was wrong.** The first version compared 91% with 36%. Its second payload left the cell faster than any published
  rate. `PHARMACOLOGY_REVIEW.md` has the finding and the re-run.
- **The size of the gap depends on the antibody's own kinetics.** With published T-DM1 binding and processing rates over 7 days,
  12 test regions gave 99% and 95% at 120 nM, where the settings above give 91% and 69% for those regions.

## Run it

```
pip install -r requirements.txt
python pipeline.py fetch      # only the needed files, read by byte range from a 2.1 GB archive on Zenodo
python pipeline.py prepare    # cell tables: tumour calls, vessels, target counts
python pipeline.py run        # 183 regions, two payload sets, about 80 s per region on one core
python pipeline.py tables     # results/*.csv
python pipeline.py export     # docs/data.js
```

`run` skips regions that are already done, so it can be stopped and restarted, or split across two terminals with
`python pipeline.py run 0` and `python pipeline.py run 1`. Downloads and per-region results go to `./cache`
(or `$VADC_CACHE`).

What was tested after the code was gathered into `pipeline.py`: `prepare` rebuilds the cell tables used for the
published numbers exactly, the region lists match, `tables` and `export` reproduce the files in this repository, and
one region simulated again from scratch matches its stored result. The second payload set reproduces the first set's
numbers for the two payloads they share. `fetch` and a full `run` were not repeated end to end.

## Checks on the solver

| Check | Result |
|---|---|
| Exact solution for one vessel in a cylinder of tissue | 2.3% error on the 5 µm grid used for tissue, 0.35% at 2.5 µm |
| Mass balance | closed to better than 1e-12 for conjugate and payload |
| Time step, 120 s against 30 s | at most 0.19% change |
| Grid, 5 µm against 1.25 µm | at most 3.6% change |
| Penetration against dose and against antigen density | monotonic in the direction the source paper reports |

`verification.ipynb` holds these tests as they ran, with their recorded output.

## What is borrowed and what is new

- **Borrowed:** the equations and rate constants, from
  [Burton, Bottino and Secomb 2019](https://doi.org/10.1208/s12248-019-0390-2). The 120 nM threshold and one payload loss
  rate come from the T-DM1 model of [Menezes et al. 2020](https://doi.org/10.1208/s12248-019-0391-1). The single-vessel
  test geometry follows [Cilliers et al. 2016](https://doi.org/10.1208/s12248-016-9940-z).
- **New:** a solver that runs those equations on a voxel grid built from a tissue section, plus the checks that it solves them correctly.

## Limits

- **Antibody kinetics.** The runs use the source paper's generic rate constants and a 72 hour window. A published T-DM1
  parameter set over 7 days nearly closes the gap at 120 nM (12 regions tested, not the whole section).
- **Vessels** are placed where cells carry endothelial transcripts. In a blind reading of 80 positions on the section's
  H&E image, a vessel was visible at 13 of 40 called vessels, absent at 11 and unclear at 16; at 40 control positions
  the counts were 1, 32 and 7. The reading was not done by a pathologist. A looser vessel rule raised the
  re-entering payload's figure for section 1 from 91% to 96%.
- **Review.** The pharmacology review is an internal check against the cited papers. No pharmacologist has signed it off.
- **Threshold.** 120 nM was estimated for one payload inside the cell. Peak concentration is not cell kill.
- RNA counts stand in for surface protein, and the antigen scale is an assumption.
- The model is two-dimensional. Vessels above and below the section are missing.
- Two sections. Regions of one tumour are not independent samples, and there is no outcome data.

## Files

- `vadc.py`: the solver. Implicit time stepping of the ADC and payload equations on a 2D grid.
- `tiles.py`: runs the solver on one 500 µm region of a section, with a 100 µm halo. Holds the payload sets.
- `pipeline.py`: fetches the data, builds the cell tables, runs every region, writes the tables.
- `analyse.py`, `export_demo.py`: collate per-region results and pack them into `docs/data.js`.
- `docs/`: the page (`index.html`), its data (`data.js`) and the link preview image. Served by GitHub Pages.
- `SPEC.md`: every equation, parameter and source. `REPORT.md`: full results and limits.
- `PHARMACOLOGY_REVIEW.md`: the model's assumptions checked against the literature, with the re-runs that followed.
- `verification.ipynb`: the solver tests as they ran.
- `results/`: per-region tables for both sections and both payload sets, the sensitivity runs, the synthetic test,
  and the vessel check (positions, reading, key and the H&E patches).

## Data

- Janesick et al. (2023), 10x Genomics Xenium FFPE human breast cancer preview data
  ([doi:10.1038/s41467-023-43458-x](https://doi.org/10.1038/s41467-023-43458-x)), taken from the mirror by Jin et al.,
  "Spatial Transcriptomics Data for jazzPanda". Zenodo, doi:10.5281/zenodo.18149456, CC-BY-4.0.
- H&E image of section 1, used only for the vessel check: tile archives of the 10x Genomics image prepared with cartloader.
  Zenodo, doi:10.5281/zenodo.10854568 (Hwang) and doi:10.5281/zenodo.15649152 (Kang and Cheng), CC-BY-4.0.
  `results/vessel_check_patches_*.png` are 64 µm cut-outs from it.

No raw data is included here. `docs/data.js` holds derived values only: cell positions within each region,
the target transcript count, and simulated payload.

## Licence

The code and the page are under the MIT licence, see `LICENSE`. The derived values in `docs/data.js` and `results/`,
and the H&E cut-outs in `results/vessel_check_patches_*.png`, come from the sources above and keep their terms: CC BY 4.0
for the Xenium data and for the H&E image. The model equations are those of Burton, Bottino and Secomb (2019); cite their paper for the model.

To cite this work, use the "Cite this repository" button on GitHub or the file `CITATION.cff`.
