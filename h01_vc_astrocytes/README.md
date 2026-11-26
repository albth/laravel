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

## Results so far

`results/soma_vessel_gaps.csv` — 34,433 somata over 47 tiles (~70% of the
volume), soma-surface-to-lumen gaps.

| cell type | n | median gap | <1 µm | <2 µm | <3 µm | soma volume |
|---|---|---|---|---|---|---|
| microglia / OPC | 2,399 | 11.3 µm | 25.3% | 30.1% | 35.4% | 178 µm³ |
| oligodendrocyte | 3,336 | 14.6 µm | 18.6% | 24.2% | 29.8% | 206 µm³ |
| pyramidal | 3,569 | 13.8 µm | 4.0% | 5.4% | 9.8% | 2,809 µm³ |
| interneuron | 2,238 | 15.2 µm | 3.4% | 5.2% | 9.3% | 1,060 µm³ |
| astrocyte | 2,388 | 14.8 µm | 3.4% | 4.0% | 7.9% | 881 µm³ |

(from the first 15,238 measured; the merged table above supersedes it.)

Of 708 interior, typical-sized astrocytes, **19 (2.7%) are vessel-coupled**
(gap < 1.5 µm) against 306 clearly typical ones. Every vc candidate reads
exactly 0.3 µm — the 512 nm grid floor — so they are touching, not merely
close. The split is bimodal, not a continuum.

`figures/verify_vc.png` shows six of them against raw EM at 32 nm: green =
astrocyte soma, blue = segmented lumen, with red blood cells visible in one
vessel. `figures/vesselzoom.png` shows why class 4 and the lumen segmentation
are different objects (wall vs lumen), not competing ones.

**Enrichment against the null is still running** and is the number comparable
to the 2.5× measured in mouse. Raw rates alone cannot answer the question.

### Limitations

* Coverage is 47 of 117 tiles; the null covers y = 346–1920 µm, roughly layer 1
  to layer 5. Layer 6 and white matter are not yet included.
* Gaps are measured on a 512 nm grid, so the resolution floor is 320 nm.
* `blood_vessels_segmented` may miss some capillaries. Incompleteness dilutes
  all cell types equally, so ratios are more robust than absolute rates.
* A soma apposed to a capillary sits outside the basal lamina, so its
  soma-to-lumen gap includes the wall (~0.5–1.5 µm). The 2 µm and 3 µm columns
  are the relevant ones for apposition; <1 µm selects cells inside the wall.

## Reproducing

`somas.csv` is not vendored here; fetch it with

```
curl -O https://storage.googleapis.com/h01-release/data/20210601/c3/tables/somas.csv
```

then run `scripts/launch.sh` (sweep) followed by `scripts/launch_null.sh`.
Both are restartable and skip tiles already recorded. Run them one at a time:
the two together exceed a 15 GB box.
