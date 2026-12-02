#!/bin/zsh
# Build the segmentation slide: two coasts (NASA imagery, Snoop Dogg / Biggie cut-outs, one-click build)
# over neuromedin U-25 in NMU.      ./run.sh [OUT_DIR]   (default ~/AF2_analysis/segmentation_slide)
set -eu
H=${0:A:h}; OUT=${1:-$HOME/AF2_analysis/segmentation_slide}; PY=~/.virtualenvs/multipep/bin/python
mkdir -p $OUT/imagery $OUT/panels $OUT/people
W="https://gibs.earthdata.nasa.gov/wms/epsg4326/best/wms.cgi?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0&STYLES=&CRS=EPSG:4326"
# BBOX = minLat,minLon,maxLat,maxLon; 10 deg lon x 8 deg lat, HEIGHT chosen so the ground is square
get() { curl -sS -f --max-time 60 -o "$OUT/imagery/$1" "$W&LAYERS=$2&BBOX=$3&WIDTH=1200&HEIGHT=$4&FORMAT=$5${6:-}"; }
get west_sat.jpg BlueMarble_NextGeneration 33,-127,41,-117 1215 image/jpeg
get east_sat.jpg BlueMarble_NextGeneration 37,-79,45,-69 1270 image/jpeg
get west_lc.png MODIS_Combined_L3_IGBP_Land_Cover_Type_Annual 33,-127,41,-117 1215 image/png "&TIME=2019-01-01"
get east_lc.png MODIS_Combined_L3_IGBP_Land_Cover_Type_Annual 37,-79,45,-69 1270 image/png "&TIME=2019-01-01"
# Wikimedia Commons, 1100 px thumbnails (it rate-limits: one file at a time)
UA="ligandFinder-slide/0.1"
for t in "Snoop Dogg 2019 by Glenn Francis.jpg"; do
  u=$(curl -sS -G -A "$UA" "https://commons.wikimedia.org/w/api.php" --data-urlencode "action=query" --data-urlencode "titles=File:$t" \
      --data-urlencode "prop=imageinfo" --data-urlencode "iiprop=url" --data-urlencode "iiurlwidth=1100" --data-urlencode "format=json" \
      | python3 -c "import json,sys; print(list(json.load(sys.stdin)['query']['pages'].values())[0]['imageinfo'][0]['thumburl'])")
  curl -sS -f -A "$UA" -o "$OUT/people/$(echo "$t" | sed -E 's/[^A-Za-z0-9.]+/_/g')" "$u"; sleep 2
done
# The Notorious B.I.G.: the English Wikipedia infobox photo (non-free, used on Wikipedia as fair use)
fn=$(curl -sS -G -A "$UA" "https://en.wikipedia.org/w/api.php" --data-urlencode "action=parse" --data-urlencode "page=The Notorious B.I.G." \
     --data-urlencode "prop=wikitext" --data-urlencode "section=0" --data-urlencode "format=json" \
     | python3 -c "import json,sys,re; print(re.search(r'\|\s*image\s*=\s*([^\n|]+)', json.load(sys.stdin)['parse']['wikitext']['*']).group(1).strip())")
sleep 2
u=$(curl -sS -G -A "$UA" "https://en.wikipedia.org/w/api.php" --data-urlencode "action=query" --data-urlencode "titles=File:$fn" \
    --data-urlencode "prop=imageinfo" --data-urlencode "iiprop=url" --data-urlencode "format=json" \
    | python3 -c "import json,sys; print(list(json.load(sys.stdin)['query']['pages'].values())[0]['imageinfo'][0]['url'])")
curl -sS -f -A "$UA" -o "$OUT/people/biggie_wiki.jpg" "$u"; sleep 2
$PY $H/make_panels.py $OUT                                         # the four map tiles (and the old bradykinin figure)
LC_ALL=en_US.UTF-8 Rscript $H/screen_peptides.R $OUT               # how NMU-25 was chosen -> peptide_screen.csv
LC_ALL=en_US.UTF-8 Rscript $H/export_prec.R $OUT P48645 P01303 P01042     # NMU, NPY, KNG1
LC_ALL=en_US.UTF-8 Rscript -e 'suppressMessages(library(data.table)); fc <- readRDS("~/AF2_analysis/lf_pepend_residue_cache.rds"); fwrite(as.data.table(fc$prec)[accession %in% c("P01303","P48645","P01042"), .(accession, gene, len = nchar(seq), n_prot, c_prot)], commandArgs(TRUE)[1])' $OUT/three_precursors.csv
$PY $H/tracks.py $OUT/feats_P48645.csv NMU "neuromedin U-25" 142 166 162,163,164,165,166 $OUT/panels/tracks_NMU   # _full/_base/_pocket.png
$PY $H/cutouts.py $OUT/people
# very-high-zoom insets: USGS aerial imagery + NLCD 2019 land cover (both public domain), ~2.6 km, ground-square
mkdir -p $OUT/zoom
for spec in "longbeach -118.18444,33.75600,-118.15556,33.78000" "coneyisland -73.99780,40.56600,-73.96620,40.59000"; do
  name=${spec%% *}; bb=${spec#* }
  curl -sS -f -A "$UA" -o $OUT/zoom/${name}_usgs.jpg "https://basemap.nationalmap.gov/arcgis/rest/services/USGSImageryOnly/MapServer/export?bbox=$bb&bboxSR=4326&imageSR=4326&size=900,900&format=jpg&f=image"
  curl -sS -f -A "$UA" -o $OUT/zoom/${name}_nlcd.png "https://www.mrlc.gov/geoserver/mrlc_display/NLCD_2019_Land_Cover_L48/wms?service=WMS&version=1.1.1&request=GetMap&layers=NLCD_2019_Land_Cover_L48&styles=&bbox=$bb&srs=EPSG:4326&width=900&height=900&format=image/png"
  sleep 1
done
$PY $H/zoom_insets.py $OUT                                         # rapper on land behind the beach, outline as a class
$PY $H/label_insets.py $OUT
python3 $H/build_slide.py $OUT $OUT/segmentation_slide.pptx        # python-pptx
$PY $H/windows_panels.py $OUT                                     # slide 2 panels
python3 $H/build_slide2.py $OUT $OUT/segmentation_slide.pptx       # appends slide 2
~/.virtualenvs/lf-plm/bin/python $H/nmu_windows_matrix.py $OUT ""   # 26-ch NMU windows, checked vs the curated model's inputs
~/.virtualenvs/lf-plm/bin/python $H/three_windows.py $OUT        # NPY / NMU / KNG1 C-end windows, checked vs the model inputs
$PY $H/preprocess_panels.py $OUT                                  # slide 3 panels
python3 $H/build_slide3.py $OUT $OUT/segmentation_slide.pptx       # appends slide 3
python3 $H/preview_slide.py $OUT/segmentation_slide.pptx $OUT/preview_after.png
HIDE="Snoop Dogg|Snoop Dogg segment|The Notorious B.I.G.|The Notorious B.I.G. segment|legend rap artist|legend rap artist label|analogy: rap artist|pocket residues" \
  python3 $H/preview_slide.py $OUT/segmentation_slide.pptx $OUT/preview_before.png
SLIDE=2 python3 $H/preview_slide.py $OUT/segmentation_slide.pptx $OUT/preview_slide2.png
SLIDE=3 python3 $H/preview_slide.py $OUT/segmentation_slide.pptx $OUT/preview_slide3.png
