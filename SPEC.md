# Virtual ADC on a tissue map: specification v0.1

Status: solver verified on idealized geometry, exercised on synthetic tissue, and run on two real tumour sections for two targets (REPORT.md).
Everything this model produces is a simulation. Nothing here is validated against patient outcomes.

## 1. What this is

A published reaction-diffusion model of antibody-drug conjugate (ADC) delivery and payload spread, run on a
map of real cells instead of a uniform block of tissue. Its purpose is one comparison: does a fixed-radius
"bystander coverage" score rank tissue regions the same way a transport model does, and if not, why.

## 2. Source model and what is changed

Equations: [Burton 2019](https://doi.org/10.1208/s12248-019-0390-2), section "Governing Equations".
Concentrations are per total tissue volume.

    dC/dt   = D_adc lap(C) - (k_on/phi_e) C Ag + k_off B            free ADC, extracellular
    dAg/dt  = k_int Ag_tot - (k_on/phi_e) C Ag + k_off B - k_int Ag  free antigen (Ag + B = Ag_tot)
    dB/dt   = (k_on/phi_e) C Ag - k_off B - k_int B                 bound ADC
    dI/dt   = k_int B - k_deg I                                     internalized ADC
    dPi/dt  = DAR k_deg I - k_out Pi + (phi_c/phi_e) k_in Pe        intracellular payload
    dPe/dt  = D_pay lap(Pe) + k_out Pi - (phi_c/phi_e) k_in Pe      extracellular payload

Vessel wall, in voxels touching a lumen (wall area per tissue volume s_v):
ADC gains s_v P_adc (C_plasma(t) - C/phi_e); payload loses s_v P_pay Pe/phi_e (washout, plasma payload taken as zero).
Plasma: C_plasma(t) = C_p0 [alpha exp(-ln2 t/tau_alpha) + beta exp(-ln2 t/tau_beta)].
The wall-exchange form is the standard permeability boundary condition; the paper gives its own numerical
treatment only in its supplement, which has not been read. This is an assumption to confirm.

Changes from the paper:

1. Antigen is a map, Ag_tot(x), set per cell. The paper uses one antigen concentration and fixed volume
   fractions of antigen-positive and antigen-negative cells mixed everywhere.
2. One intracellular payload pool per voxel (a voxel belongs to one cell) instead of two mixed pools.
3. A 2D plane crossed by vessels at right angles, per unit depth. The paper uses a 3D vessel network
   mapped from a rat tumour.
4. As in the paper, cell death does not feed back on the kinetics.

## 3. Parameters

From Burton 2019, Table III (bystander simulations, Fig. 6 column unless noted):

| Parameter | Value | Note |
|---|---|---|
| D_adc | 15 um2/s | |
| P_adc | 0.003 um/s | |
| k_on | 2e-4 /(nM s) | |
| k_off | 1e-5 /s | |
| k_int | 1e-4 /s | |
| k_deg | 1e-4 /s | 1e-5 in the Fig. 5 column |
| phi_e | 0.4 | extracellular volume fraction |
| D_pay | 1, 10, 100 um2/s | the three values of Fig. 5; Table II marks 100 as assumed |
| P_pay | 1 um/s | |
| k_out | 1e-4 /s | |
| k_in | 1e-3 /s | set to 0 for payloads that do not re-enter cells; see section 10 for their loss rates |
| DAR | 4 | Fig. 5 value; Fig. 6 uses 1 |
| alpha, beta, tau_alpha, tau_beta | 0.4, 0.6, 2 h, 60 h | the paper shortened tau_beta for run time |
| Ag_tot | 500 nM | where 1e-3 nM is about 1 receptor per cell (Table II note) |

From [Cilliers 2016](https://doi.org/10.1208/s12248-016-9940-z), Table 2: capillary radius 8 um, Krogh radius 75 um.
From [Menezes 2020](https://doi.org/10.1208/s12248-019-0391-1): intracellular kill threshold 120 nM for DM1,
with 10 and 500 nM as its sensitivity range; central volume 1.2 mL (Table II).

Assumptions of mine, each to be confirmed:

- Dose to plasma: 139 nM per mg/kg (150 kDa, 1.2 mL central volume, 25 g mouse). Section 5 suggests this may be high.
- Vessels in a section are taken as cross-sections of vessels running at right angles to it.
- "Reached" means peak intracellular payload at or above a threshold. The threshold is payload-specific;
  120 nM is for DM1 and is used only as a reference point.

## 4. Numerical method

Voxel grid, 5-point Laplacian, no flux at the domain edge. Implicit Euler in time. The ADC equations are solved
together by Newton iteration each step; the payload equations are linear and solved with one factorization.
Lumen voxels are removed and each vessel's wall area 2 pi r_c is shared by the voxels that touch its lumen.
Several payloads can ride on one ADC solution because payload does not act back on the ADC.

## 5. Verification (run 2026-12-25)

| Test | Criterion | Result |
|---|---|---|
| T1 Exact solution: one vessel in a disc, unsaturated binding, steady state | max relative error <= 5% | 2.3% at 5 um, 0.35% at 2.5 um, 0.21% at 1.25 um |
| T2 Mass balance, saturating run | <= 0.5% | ADC 9e-15, payload 6e-13 |
| T3 Time step: 120 s and 60 s against 30 s | <= 2% | <= 0.19% and <= 0.06% on three outputs |
| T4 Grid: 5 um and 2.5 um against 1.25 um | <= 5% | <= 3.6% and <= 1.0% (largest on the minimum payload) |
| T5 Symmetry: spread of peak bound ADC among voxels at one radius | report | 6.8% at 2.5 um |
| T6a Penetration grows with dose (1, 5, 10, 30, 100 mg/kg; 500 nM antigen) | monotonic | 0, 10, 17.5, 40, 67 um |
| T6b Penetration shrinks with antigen (50, 150, 500, 1500 nM; 10 mg/kg) | monotonic | 67, 40, 17.5, 7.5 um |

T1 with the vessel as a line source instead of a ring gives a 5% bias, so the ring form is used.

Comparison with the paper (not a pass/fail test, because geometry and time point differ): antigen saturation
within 10 um of a vessel, for 30/50/90% antigen-positive cells.

| Dose | This solver, Krogh cylinder of radius 52.96 um | Paper, Fig. 6 caption, 3D network |
|---|---|---|
| 1 mg/kg | 0.26, 0.21, 0.16 | 0.15, 0.116, 0.088 |
| 5 mg/kg | 0.70, 0.64, 0.56 | 0.551, 0.448, 0.36 |
| 10 mg/kg | 0.87, 0.81, 0.76 | 0.806, 0.681, 0.574 |

Same ordering and trends, values 1.1 to 1.8 times higher. Candidate causes: the dose conversion, the geometry,
the time point. This must be resolved before any absolute number is quoted.

## 6. Tissue inputs (real data, next step)

- Cells: centroid, tumour label, target transcript count. Each voxel takes its nearest cell.
- Vessels: cells called endothelial, each group of them a vessel of radius r_c. The rule as run, and its check against the image, are in section 10.
- Antigen: receptors per cell proportional to the cell's target transcript count, scaled so that target-positive
  tumour cells average 1e4, 1e5 or 1e6 receptors (three scenarios). RNA stands in for surface protein.

## 7. Analysis declared before the real-tissue run

- Units: square tiles of 500 um with at least 50 tumour cells. Tiles of one tumour are not independent samples.
- Fixed-radius score: share of target-negative tumour cells within 25 um, and within 50 um, of a target-positive one.
- Model outputs per tile: median peak intracellular payload in target-negative tumour cells; share of tumour
  cells at or above 10, 120 and 500 nM.
- Comparison: Spearman rank correlation between the tile rankings, and the tiles whose rank changes most,
  with distance to vessels and antigen density as candidate causes.
- Controls: positive labels shuffled among tumour cells; uniform ADC delivery (no vessels) to separate
  delivery from payload spread.
- Sensitivity: payload diffusivity 1, 10, 100; k_in; dose; antigen scale; segmentation; positivity threshold.
- Whatever comes out is reported, including agreement between the two rankings.

## 8. Decisions that are not mine

1. Which data: the 450 um crop (about 2,000 cells) for a first check, then a full section for tiles.
2. Which payload parameter sets stand for which real drugs. This needs a reviewer with drug-transport training.
3. The antigen scale and the reach threshold used for any headline number.

## 9. Limits

RNA is not surface protein. A section is 2D and vessels cut at an angle are treated as perpendicular.
Parameters come from mouse xenograft models and one paper's choices. No cell death, no immune effects,
no interstitial flow. Not validated against any patient outcome.

## 10. What changed after this specification was written (2026-12-26)

Sections 1 to 9 are the specification as written before the tissue runs. These points were settled later; the code is the reference.

- **Tumour cells** (`pipeline.build_cells`): at least 3 epithelial transcripts (EPCAM, KRT8, KRT7, CDH1) and at least 3 times the summed
  transcripts of the other-lineage markers listed in the code.
- **Endothelial cells:** at least 5 endothelial transcripts (PECAM1, VWF, CLEC14A, EGFL7, KDR, MMRN2, CD93, SOX17, SOX18, ESM1, ANGPT2),
  more than twice the epithelial sum, more than the immune sum and more than the fibroblast sum. Called cells within 15 um of each other
  are merged into one vessel at their centroid. A first, looser rule (at least 3, and more than the epithelial sum) was replaced; its results are kept in
  `results/sample1_erbb2_regions_loose_vessels.csv`.
- **Vessel check against the H&E image:** done by blind reading of 80 positions. A vessel was visible at 13 of 40 called vessels, absent at 11 and
  unclear at 16; at 40 control positions, 1, 32 and 7. See `REPORT.md`.
- **Antigen scale for the headline runs:** target-positive tumour cells average 1e6 receptors (1000 nM), per section.
- **Payload sets** (`tiles.PAY` and `tiles.PAY_REVIEW`): payloads that re-enter cells use the table in section 3 with D_pay of 1, 10 or 100.
  Payloads that do not re-enter have k_in = 0 and D_pay = 10 and differ in k_out: 0 (stays in the cell, the source paper's no-bystander case),
  3.3e-6 /s (58 h half-life), 3.94e-5 /s (Menezes 2020) and 1e-4 /s (the first version). `PHARMACOLOGY_REVIEW.md` gives the reasons.
- **Time step on tissue:** 960 s, checked against a short step on a real crop (largest per-cell difference 0.07%).
- **Decision 2 of section 8 stands:** no payload set is mapped to a named drug.

