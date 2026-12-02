# Segmentation slide (2026-11-17)

One slide explaining segmentation. Satellite and segmented images of the US west coast
(left, the N-terminus) and east coast (right, the C-terminus), with Snoop Dogg rising
out of the Pacific and the Notorious B.I.G. out of the Atlantic. Below them, neuromedin
U-25 in NMU with relASA, AlphaMissense mean, conservation, and the per-residue
segmentation without and with pocket residues. `./run.sh` rebuilds it.

## Choosing the peptide (`screen_peptides.R`)

All 105 docked peptides (10_7's funnel and pocket rule on `knowns.rds`, chemokines
out), window = peptide +/- 10 residues. Per peptide: AUC of pocket residues against the
rest of the window, for relASA, `mean_afm` and `cons_rs_n`.

- Pooled, **relASA does not separate pocket residues** (median AUC 0.51), while
  AlphaMissense (0.86) and conservation (0.77) do. No peptide is strongly specific on
  all three; relASA is always the weakest.
- Requested: fewer pocket than non-pocket residues. Of 35 candidates (3 <= pocket <
  non-pocket, length <= 30, no all-zero structure), **neuromedin U-25** (NMU 142-166,
  NMUR1, ipTM 0.71) was picked: 5 pocket residues (FRPRN, 162-166, the known active
  C-terminal core) vs 20. AlphaMissense pocket / rest of peptide / flanks = 0.82 / 0.27 /
  0.48; conservation 0.97 / 0.77 / 0.82; relASA 0.86 / 0.82 / 0.72.
- Runner-up β-MSH (POMC 217-234, pocket HFRWG) was rejected: the flank just after it
  (the start of β-endorphin) scores as high on AlphaMissense as the pocket.
- The first version used bradykinin (KNG1 381-389), where 7 of 9 residues are pocket;
  `make_panels.py` still draws that figure.

## Images

- Google satellite imagery cannot be fetched without a paid API key, so the maps are
  NASA public-domain imagery from GIBS: Blue Marble Next Generation (true colour) and
  MODIS MCD12Q1 IGBP land cover (2019), a per-pixel segmentation of the same area. The
  GIBS colour legend returned 404, so land-cover colours are grouped into five classes
  nameable from the colour alone.
- Snoop Dogg: photo by Glenn Francis, www.PacificProDigital.com, CC BY-SA 4.0 (the cut-out is an
  adaptation, so it stays CC BY-SA). The Notorious B.I.G.: the English Wikipedia infobox photo
  (`Biggie_Smalls_1997.jpg`, 265 x 377), which is NON-FREE: Wikipedia uses it as fair use and
  presumes Lori Shepler / Los Angeles Times, 1997. Fine in a talk; do not post the slide publicly
  with it. Commons has no free photo of him; a typographic illustration (CC BY 2.0) looked blurry
  at ~1 inch, and Jay-Z (Joella Marano, CC BY-SA 3.0) was a stand-in until Kevin asked for this
  photo. `cutouts.py` still cuts Jay-Z if `jayz_original.jpg` is present.
- `cutouts.py`: Snoop and Jay-Z: background = near the colour of the top band and upper sides
  AND connected to those edges. Biggie: background = unsaturated (wall and carving s 0.19-0.26;
  skin 0.4-0.56, shirt 0.78) plus dark brown, and beside the head at ear-to-shoulder height
  anything wider than the head that is not the red shirt (the carving there is as saturated
  as skin). Each cut-out's mask, filled with the pocket blue, is its 'rap artist' segment.

## The build (one click)

Before the click: maps, land-cover segmentation, 'ocean ≈ cleavage context, land ≈ peptide,
beach ≈ cleavage site', and the 1D figure segmented without pocket residues. The click
brings in together (PowerPoint 'Appear', one clickEffect + withEffects): the two rappers, their
silhouettes as a 'rap artist' segment in the segmented maps and the legend, 'rap artist ≈
pocket residues', and the pocket layer of the 1D figure. `tracks.py` draws that figure as two
pixel-aligned layers (`_base` + transparent `_pocket`; they recompose `_full` to within
anti-aliasing, 0.01% of pixels).

## Slide 2: anchored windows (`windows_panels.py`, `build_slide2.py`)

One question per window: is there a peptide end at the anchor? 2D: three windows over the
east-coast segmentation on the northern Jersey Shore (lat 40.2, lon -74.0, the straightest
north-south stretch of that coast: 17 px of spread over 80 rows), anchored on the coast or
shifted inland / out to sea by 1/6 of a window. 1D: NMU's C-terminal windows as the model
builds them (`LF_PEPEND`: 36 residues, the C end at position 28), anchored on N166 (the end of
neuromedin U-25, target 1) and shifted by 6 residues: F160 inside the peptide and G172 in the
CT-context (target 0; that window runs past residue 174 into padding). Labels follow
`lf_pepend_labels`. The map window is centred on the coast; the 1D window keeps the model's
real geometry, end at 28 of 36.

## Slide 3: preprocessing (`nmu_windows_matrix.py`, `preprocess_panels.py`, `build_slide3.py`)

Every input gets the same shape. Images: one scene, one resolution, equal tiles, 3 channels per
pixel. Sequences: one 36-residue C window per candidate anchor (NMU: 140, anchors 35-174; five
shown), one residue per position, 26 channels (Kevin's suggestion: 26 vs 1 or 3 for images).
- `nmu_windows_matrix.py` builds the windows from the residue features (+ a residue one-hot for
  AAswap) and checks them against the arm's stored model inputs (`in/arrays.npz`, all folds and
  splits). 13 of 140 NMU windows are stored there (candidate pool + training windows) and all 13
  match exactly, for both the curated 26-channel and the AAswap 43-channel arms, including the
  positive (anchor 166) in all 5 folds and anchor 160 (slide 2's -6 window) as a training negative.
- Every channel of the model input lies in 0-1 (41,870 candidate windows, both arms). Padding =
  every channel 0 and the padding channel 1, exactly.
- The deployed arms use 43 (AAswap) or 37 (ESM-C) channels; the slide headlines the curated 26.

**Slide 3, second version (Kevin: too much on offsets, which slide 2 covers; not enough on the
fixed window size and the anchor).** The sequence row now shows three known C ends on precursors
of very different length (NPY 97 aa / end 64, NMU 174 / 166, KNG1 644 / 389 = bradykinin), each
with the same 36-residue window; the three windows aligned under a ruler '27 before | anchor |
8 after', position 28 outlined through all three; then the NMU window's 26 channels by family.
`three_windows.py` builds them and finds each verbatim in 10 of the curated model's arrays (every
fold's candidate pool plus its train or val split).

**Rappers on land (2026-11-17, Kevin: 'rightfully' - pocket residues are part of the peptide, so
the rap artists belong on land).** `place_on_land.py` searches positions of each silhouette (0.9 in
wide) over the segmented map, keeps those with < 1% of it over any water, and takes the one nearest
the open ocean (water connected to the map's ocean edge; lakes and bays do not count). Snoop lands
on the Central Valley / Sierra; Biggie on Pennsylvania / New Jersey with his shoulder at New York
harbour, right behind the east coast, as NMU's pocket residues sit at its C end. The photos fade
out at the shoulders; the silhouettes stay hard-edged, a land-cover class like the others.

**Rappers as zoom insets (2026-11-17, Kevin: 'show the rappers as inlay from a very high zoom onto LA
and New York').** On the click, a marker on Long Beach (LA) and on Coney Island (NYC), two callout lines,
and an inset (0.8 in, ~2.6 km of ground) in each map's ocean corner. Satellite insets: USGS aerial
imagery; segmented insets: NLCD 2019 land cover (30 m) in the slide's five classes, where the beach
sand is 'barren' and shows as a grey band between the water and the city. `zoom_insets.py` stands
each rapper on land, centred, as near the open ocean as possible with < 1% of the outline on water,
< 3% on sand, and every outline pixel at least 7% of the inset from the ocean, so the beach stays
visible. Both beaches were chosen for the analogy (ocean, beach, then the rapper on land); Long Beach is
Snoop's hometown and Coney Island is in Brooklyn. `place_on_land.py` (the previous, whole-map
placement) is no longer used.

**Slide 1 built in three clicks (2026-11-17).** Start: title, coast names, the two satellite images.
Click 1: the segmented maps, their captions and the five-class legend. Click 2: the peptide - the NMU
figure without pocket, '≈ N-terminus' / '≈ C-terminus' (the coast headings are two text boxes so this
part can wait) and 'ocean ≈ cleavage context, land ≈ peptide, beach ≈ cleavage site'. Click 3: the
rappers' zoom insets, 'rap artist' in the legend and the analogy, and the pocket layer. `STEPS` in
`build_slide.py` holds the groups; each click is one `p:par` waiting on `delay="indefinite"`, its first
effect a clickEffect and the rest withEffect (PowerPoint 'Appear').

**Kevin's PowerPoint edits to slide 1 (saved 09:15, 11-17), now in `build_slide.py`:** 'bare' taken out of
the legend (rap artist moved up a row); 'beach ≈ cleavage site' taken out of the analogy line (the
rap-artist part stays at x 6.33); the pocket layer split into two pictures from the same PNG - the
track highlighting (top 80%) and the with-pocket row (bottom 20%). His 09:15 file is kept as
`~/Desktop/segmentation_slide_backup_0915.pptx`. Lesson: check the Desktop copy before overwriting
it; he edits the deck in PowerPoint between requests.
