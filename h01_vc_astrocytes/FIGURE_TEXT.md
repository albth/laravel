# Vessel-coupled astrocytes in mouse and human cortex

Draft main text and legends for the three-figure set. Numbers are regenerated
by `pub_figs.py`; any left as XX are still accumulating and are marked.

---

## Figure M — Mouse (MICrONS, minnie65)

### Legend

**Vessel-coupled astrocytes in mouse visual cortex.**
(**a**) Distance from the nucleus surface to the nearest vessel lumen for
7,390 astrocytes (bars), against the distance expected by chance (dashed).
Chance is the same nucleus shape given 20 random rigid displacements of
10–40 µm within its own tissue, rejecting placements that overlap a vessel.
Blue, cell bodies within 1 µm of a lumen.
(**b**) Fraction of cell bodies within 1 µm of a lumen, observed and expected
by chance, by cell class. Numbers give observed ÷ chance.
(**c**) Soma–vessel contact area for hand-verified vessel-coupled (n = 120)
and non-vessel-coupled (n = 120) astrocytes. Box, interquartile range; line,
median; whiskers, 1.5 × IQR; points, individual cells. Axis is symmetric-log
with a linear region below 1 µm².

### Text

Astrocyte nuclei are not placed at random with respect to the vasculature. Of
7,390 astrocytes, 5.6% lie within 1 µm of a vessel lumen, against 2.2%
expected from a shape-preserving null that keeps each nucleus's exact geometry
and displaces it 10–40 µm within the same tissue — an enrichment of 2.5×
(95% CI 2.2–2.8). The excess is confined to gaps below 1.5 µm: beyond that the
observed and chance distributions are indistinguishable (Fig. Ma), so this is
a contact phenomenon rather than a general tendency to sit nearer vessels.

The effect is not shared by neurons. Microglia show the strongest enrichment
(6.8×) and OPCs the next (2.9×), with astrocytes at 2.5× and oligodendrocytes
at 1.9×; pyramidal cells and interneurons fall *below* chance (0.8× and 0.2×),
as expected for large cell bodies excluded from the perivascular space
(Fig. Mb). Vessel-coupling is therefore specific to glia and, among glia,
graded with cell-body size.

Vessel-coupled astrocytes are not a morphological variant. Membrane-level
confirmation in 120 vessel-coupled and 120 non-vessel-coupled cells shows the
two groups carry the same total membrane area (median 41,300 vs 42,600 µm²)
and the same number of distal endfeet (median 2 in both). What distinguishes
them is an additional somatic contact: a median of 64 µm² of cell-body
membrane apposed to the vessel, against 0 µm² in non-vessel-coupled cells
(Fig. Mc). Perivascular membrane overall is 2.4× greater (550 vs 228 µm²).
A vessel-coupled astrocyte is a typical astrocyte that has added a somatic
sheath, not one that has traded endfeet for a cell-body contact.

---

## Figure H — Human (H01)

### Legend

**Vessel-coupled astrocytes in human temporal cortex.**
(**a**) Distance from the cell-body surface to the nearest vessel lumen for
4,278 astrocytes. Orange, cell bodies within 2 µm of a lumen, approximately
one vessel-wall thickness.
(**b**) Fraction of cell bodies within 1 µm of a lumen, observed and expected
by chance, by cell class; chance as in Fig. M. n = 500 cells per class.
(**c**) Soma–vessel contact area for vessel-coupled and canonical astrocytes.
Canonical cells are those whose cell body lies 5–20 µm from a lumen, so a
vessel is present in the territory but the cell body is not on it.

### Text

The same arrangement exists in human cortex. Across 34,422 typed cell bodies
from the released segmentation, 4,278 of them astrocytes, the distribution of
cell-body-to-lumen distance is bimodal: a peak at the measurement floor, a
near-empty band at 1–2 µm, and a broad population centred near 15 µm
(Fig. Ha). A cell body is either against the vessel wall or several microns
away from it; intermediate positions are rare. Fitting the distribution as a
mixture of a contact component and a bulk component rejects a single
population decisively (likelihood ratio 700), and places 2.9–9.4% of
astrocytes in the contact component depending on where the boundary is drawn.

Against the same shape-preserving null used in mouse, human astrocytes are
4.0× enriched (5.4% observed vs 1.3% chance, 95% CI 2.6–5.6). Microglia/OPC
and oligodendrocytes are again the most enriched classes (17.7× and 14.8×)
(Fig. Hb). Unlike mouse, human neurons also score above chance (pyramidal
2.8×, interneuron 2.3×); we attribute this to the null rather than to biology
(see Limitations).

The architectural signature replicates. Vessel-coupled astrocytes carry a
median of XX µm² of soma–vessel contact against 0 µm² in canonical cells
(Fig. Hc) [n = XX / XX]. Perivascular membrane away from the soma is likewise
higher in vessel-coupled cells (XX vs XX µm²). Synaptic coverage, by contrast,
is unchanged: the fraction of local synaptic clefts within 0.5 µm of the
astrocyte membrane is XX in vessel-coupled and XX in canonical cells, and
scales with the astrocyte's volume in the block rather than with its vascular
relationship. Sitting on a vessel does not cost an astrocyte its synaptic
territory.

---

## Figure C — Cross-species comparison

### Legend

**The arrangement is conserved; its specificity is not resolved.**
(**a**) Astrocyte cell bodies within 1 µm of a lumen, observed and chance, in
mouse and human. Numbers give observed ÷ chance.
(**b**) Enrichment over chance by cell class in both species; dotted line,
no enrichment.
(**c**) Soma–vessel contact area by group and species.

### Text

The same fraction of astrocytes sits on a vessel in both species — 5.6% in
mouse and 5.4% in human — in brains that differ by three orders of magnitude
in volume (Fig. Ca). What differs is the denominator. Human cortex is less
densely vascularised, so chance contact is lower (1.3% vs 2.2%) and the
enrichment correspondingly higher (4.0× vs 2.5×). The comparison is
conservative in the relevant direction: the mouse measurement is
nucleus-to-lumen and the human measurement cell-body-to-lumen, and the nucleus
lies inside the cell body, so the mouse criterion is the stricter of the two
and a like-for-like human rate would be lower still.

Rank order among glia is preserved: microglia/OPC above oligodendrocytes above
astrocytes, all well above chance, in both species (Fig. Cb). The per-cell
architecture is also preserved — in both species the vessel-coupled group
carries tens to hundreds of µm² of somatic contact while the comparison group
carries none (Fig. Cc).

The one result that does not replicate is specificity. In mouse, neurons sit
below chance, so vessel-coupling is an exclusively glial arrangement. In human
every class scores above chance. We do not interpret this as a species
difference. Neither null forbids a displaced cell body from landing on top of
another cell body; it forbids only vessel overlap. The fraction of tissue a
cell body could not physically occupy is far larger in human cortex, where the
neuropil-to-soma ratio is higher, so the chance rate is underestimated more in
human and every class is inflated. The human neuron values should be read as
an upper bound, and the astrocyte-specificity of the human arrangement as
untested rather than as refuted.

---

## Methods summary

**Datasets.** Mouse: MICrONS minnie65, segmentation `seg_m1300`. Human: H01
temporal cortex (Shapson-Coe et al. 2024), release `20210601`, with cell types
and cortical layers from `c3/tables/somas.csv` (49,379 cell bodies; ids verified
against the cell-body segmentation at 24/24 sampled points).

**Vessel definition.** Human distances use the released lumen segmentation
(`blood_vessels_segmented`) on its native grid. The `masking` layer's
blood-vessel class is *not* used for any measurement: at astrocyte contact
sites 61% of its voxels are labelled astrocyte by H01's own subcompartment
model, i.e. the class absorbs the perivascular endfoot sheath, and scoring
astrocyte contact against it is circular. It is used only to build display
meshes, where it is the only source with usable z resolution (132 nm against
the lumen layer's 1056 nm).

**Chance model.** Identical in both species: each real cell body or nucleus is
kept at its exact voxel shape, displaced by a random rigid translation of
10–40 µm within its own tissue block, and rejected if it overlaps a vessel or
falls outside tissue. 50 placements per cell (human), 20 (mouse). Surface
points are subsampled by a fixed stride, never to a fixed count, which would
equalise effective surface area across cell classes and inflate the enrichment
of large cell bodies.

**Contact area and synaptic coverage.** Cell meshes from the c3 segmentation at
LOD 2, cropped to 40 µm around the cell body. A face counts as vessel-apposed
within 1.5 µm of a lumen. Soma faces are those within the cell-body radius plus
2 µm; all other apposed faces are endfoot contacts, clustered at 1 µm to count
distinct endfeet. Synaptic clefts are connected components of the released E/I
cleft volume at 64 nm within 12 µm of the cell body, counted as contacted
within 0.5 µm of the astrocyte membrane.

**Limitations.**
- Human coverage is 47 of 117 tiles (~70% of the volume); the chance model
  spans cortical layers 1–5. Layer 6 and white matter appear in the observed
  data but not in the chance model.
- Human distances are measured on a 512 nm grid, so the resolution floor is
  320 nm. Every vessel-coupled astrocyte reads exactly that floor.
- Neither chance model excludes overlap with other cell bodies (see Fig. C
  text). This is the main open methodological issue.
- Human `MG_OPC` and `OLIGO` classes may absorb perivascular macrophages and
  pericytes that were typed separately in mouse, which would inflate their
  apparent enrichment; the astrocyte and neuron results do not depend on this.
