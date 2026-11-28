# Vessel-coupled astrocytes in human cortex (H01)

Port of the MICrONS vc-astrocyte analysis to **H01**, the ~1 mm³ petavoxel
fragment of human temporal cortex (Shapson-Coe et al., *Science* 2024).
Data: `gs://h01-release/data/20210601`, CC-BY-4.0.

The question is the same as in mouse: *is an astrocyte cell body sitting
against a blood vessel a real population, or a chance consequence of how many
cell bodies and vessels share the tissue?*

## Why H01 is better equipped than MICrONS for this

| need | MICrONS | H01 |
|---|---|---|
| cell type | SVM predictions + hand curation | `c3/tables/somas.csv`, 49,379 typed somata |
| cell body | nucleus segmentation (proxy) | `cell_bodies`, a real soma segmentation |
| vessel | detected by per-slice z-score + hysteresis | `blood_vessels_segmented`, a released lumen segmentation |

`c3/tables/somas.csv` is **not listed on the data release page** but is the key
file: 49,379 somata with `celltype`, `layer`, coordinates and c3 segment ids.

```
OLIGO 20139 · PYRAMIDAL 8803 · MG_OPC 6536 · ASTROCYTE 5474 · INTERNEURON 4688
SPINY_ATYPICAL 1535 · UNCLASSIFIED_NEURON 868 · UNKNOWN 692
BLOOD_VESSEL_CELL 285 · SPINY_STELLATE 193 · C_SHAPED 166
```

Its coordinates are in **8 × 8 × 33 nm** units and `soma_id` **is** the
`cell_bodies` segment id — verified by sampling the segmentation at 24
annotated points (24/24 exact matches, `scripts/frame.py`).

## Three defects in the released data, and how they were handled

**1. `cell_bodies` at the 512 nm scale is empty.**
Scales 0, 1, 3 and 4 carry ids; the 512 nm scale returns all zeros across the
volume. Anything reading that mip silently measures nothing. The pipeline
asserts non-empty at startup and uses the 256 nm scale.

**2. `masking` class 4 (blood vessel) cannot be used as the contact surface.**
Class 4 is the model's blood-vessel class and does mark real vessels, but

* it also fires on ~22,000 sub-micron specks per 300 µm block. They hold only
  9% of the class-4 volume but place a "vessel" voxel beside every soma — the
  first run reported **97% of all cells touching a vessel**. Keeping only
  connected components ≥ 100 µm³ leaves 140 real vessels at 2.9% volume
  fraction and retains all the lumen (`scripts/vesselcheck.py`).
* more seriously, it **absorbs the perivascular astrocyte endfoot sheath**.
  At astrocyte contact sites, the 6-class subcompartment model calls the
  class-4 voxels:

  | label | share |
  |---|---|
  | **astrocyte (102)** | **61%** |
  | unlabelled | 20% |
  | soma | 13% |
  | axon / dendrite | 6% |

  and only **2 of 60** such sites had any segmented lumen within 2.5 µm. So
  astrocytes score as "touching vessel" largely because their own membrane is
  labelled vessel. Scoring astrocyte contact against class 4 is circular and
  the resulting 83% contact rate is an artefact (`scripts/validate_contact.py`).

  **The analysis therefore uses `blood_vessels_segmented` (lumen).** It is
  curated and cannot contain astrocyte membrane, and it validates against
  anatomy: 0.98% volume fraction, median tissue-to-lumen distance 22.7 µm,
  correct for human cortex where intercapillary spacing is ~40–60 µm.

**3. `blood_vessels_segmented` is 1056 nm in z; `masking` is 528 nm.**
Combining them on a shared grid without resampling deletes the upper half of
the slab's vessels, inflating gaps for every soma above z ≈ 87 µm.

## Pipeline

* `scripts/pass1b.py` — tiles the slab in XY (320 µm + 28 µm halo, full z) and
  measures, for every typed soma, the minimum distance from its surface voxels
  to the vessel surface. Records both the lumen gap (used) and the class-4
  wall gap (kept only to document the artefact). Shardable across workers.
* `scripts/pass2_null.py` — **shape-preserving null.** Each real soma shape is
  dropped at 60 random valid positions in its own tile — inside tissue, not
  overlapping a vessel — and the same gap is measured. Observed ÷ chance is the
  enrichment. Observed and null are recomputed on one common 512 nm grid so the
  two are measured identically. Tiles are stratified across y (cortical depth).
* `scripts/pick_exemplars.py`, `scripts/verify_vc.py` — exemplar selection and
  EM verification of the contact calls.

Chance, not other cell types, is the right control: raw contact rate tracks
soma volume, and astrocyte somata (881 µm³) are about a third the size of
pyramidal somata (2,809 µm³).

## Results

`results/soma_vessel_gaps.csv` — 34,433 somata over 47 tiles (~70% of the
volume). `results/null_enrichment.csv` — 2,500 somata (500 each of five
classes) over 12 depth-stratified tiles, 50 displacements each.

### Enrichment against the shape-preserving null

Contact = soma surface within 1 µm of a vessel lumen. Chance = the same shape
given 10-40 µm random rigid displacements in its own tissue, as in MICrONS.

| cell type | n | surface (vox) | observed | chance | enrichment | 95% CI |
|---|---|---|---|---|---|---|
| **astrocyte** | 500 | 2,175 | 5.40% | 1.34% | **4.03×** | 2.65–5.52 |
| microglia / OPC | 500 | 369 | 20.00% | 1.13% | 17.67× | 14.82–21.07 |
| oligodendrocyte | 500 | 444 | 13.40% | 0.91% | 14.76× | 11.57–18.52 |
| pyramidal | 500 | 4,369 | 5.00% | 1.78% | 2.82× | 1.80–3.91 |
| interneuron | 500 | 2,092 | 3.00% | 1.32% | 2.27× | 1.25–3.47 |

Chance scales with soma surface (pyramidal 1.78% > astrocyte 1.34% >
microglia 1.13%), which is the sanity check that the null is behaving.

### Human vs mouse

| | mouse (MICrONS) | human (H01) |
|---|---|---|
| observed astrocytes contacting | 5.59% | 5.40% |
| chance | 2.23% | 1.34% |
| **enrichment** | **2.51×** (2.24–2.78) | **4.03×** (2.65–5.52) |
| astrocyte ÷ pyramidal enrichment | 3.0× | 1.4× |
| astrocyte ÷ interneuron enrichment | 14.4× | 1.8× |

**The same share of astrocytes sits on a vessel in both species, and in both
it is well above chance.** Human cortex is less vascular, so chance is lower
and the enrichment ratio is correspondingly higher. The comparison is
conservative in the right direction: MICrONS measured *nucleus*-to-lumen and
H01 measures *soma*-to-lumen, and the nucleus sits inside the soma, so the
mouse criterion is the stricter one.

What does **not** replicate is the specificity. In mouse, neurons were
*depleted* (pyramidal 0.84×, basket 0.17×) so the effect was astrocyte-
specific; in human every class scores above chance, and astrocytes exceed
pyramidal cells by only 1.4×. Neither null rejects overlap with other cell
bodies, only with vessels, so random placements can land where no soma could
sit — a bias that grows with the neuropil-to-soma ratio, which is far higher
in human. Treat the human cross-type contrast as an upper bound on
specificity until a cell-body-aware null is run.

Two classes diverge sharply between species: oligodendrocytes (14.8× human
vs 1.9× mouse) and microglia/OPC (17.7× vs 6.8×). Either human perivascular
glial positioning genuinely differs, or H01's `MG_OPC` and `OLIGO` classes
absorb perivascular macrophages and pericytes that MICrONS typed separately.
Not resolved here; the astrocyte and pyramidal numbers do not depend on it.

### Prevalence and morphology

Of 708 interior, typical-sized astrocytes, **19 (2.7%) are vessel-coupled**
(gap < 1.5 µm) against 306 clearly typical ones. Every vc candidate reads
exactly 0.3 µm — the 512 nm grid floor — so they are touching, not merely
close. The split is bimodal, not a continuum.
`figures/verify_vc.png` shows six against raw EM at 32 nm.

The two animation exemplars are the contrast in one frame:

| | typical (soma 11974, L3) | vessel-coupled (soma 8108, L4) |
|---|---|---|
| soma surface → lumen | 22.6 µm | 0.3 µm |
| distal endfeet | 3 | 0 |
| cell-body contact | no | yes, with sheath |

`movie/` rebuilds the 42 s split-screen animation from the released meshes:
`export_cell.py` writes the classified cell and vessel surfaces,
`movie.html` renders them, `render.sh` captures and encodes.

### Limitations

* Coverage is 47 of 117 tiles; the null spans y = 346–1920 µm, roughly layer 1
  to layer 5. Layer 6 and white matter are not included.
* Gaps are measured on a 512 nm grid, so the resolution floor is 320 nm.
  Surface points are subsampled by a fixed stride (never to a fixed count,
  which would equalise effective surface area across cell types and inflate
  the enrichment of large somata).
* `blood_vessels_segmented` may miss some capillaries. Incompleteness dilutes
  all cell types equally, so ratios are more robust than absolute rates.
* A soma apposed to a capillary sits outside the basal lamina, so its
  soma-to-lumen gap includes the wall (~0.5–1.5 µm).

## Reproducing

`somas.csv` is not vendored here; fetch it with

```
curl -O https://storage.googleapis.com/h01-release/data/20210601/c3/tables/somas.csv
```

then run `scripts/launch.sh` (sweep) followed by `scripts/launch_null.sh`.
Both are restartable and skip tiles already recorded. Run them one at a time:
the two together exceed a 15 GB box.

## Presentation figures

`scripts/simple_figs.py` builds two one-argument figures:

* `figures/Fig1_h01_simple.*` — **"a cell body is either on a vessel or it is not"**:
  the distance distribution (bimodal, with a near-empty 1-2 um band), observed vs
  chance per cell class, and the layer breakdown (every layer plus white matter,
  commonest in layer 5 at 8.7%).
* `figures/Fig2_compare_simple.*` — **"the same share of astrocytes in both
  species"**: 5.4% human vs 5.6% mouse observed, but lower chance in human, so
  higher enrichment; plus the per-class comparison with its caveat on the figure.

Spec, presentation scripts and the honest limits:
https://claude.ai/artifact/YZmuRSJVyPirA29FCMX22E
