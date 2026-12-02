"""One slide: segmentation in 2D (two coasts) and 1D (neuromedin U-25 in NMU), built in 3 clicks.
Start: the title, the two satellite images and the coast names. Click 1: the segmented maps and
their legend. Click 2: the peptide (the NMU figure segmented without pocket), '≈ N/C-terminus' and
'ocean ≈ cleavage context, land ≈ peptide, beach ≈ cleavage site'. Click 3: the rappers (zoom
insets on Long Beach and Coney Island, their outlines as a 'rap artist' class), the pocket
residues as a separate segment, and 'rap artist ≈ pocket residues'."""
import sys, pathlib, copy
from lxml import etree
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR
from PIL import Image, ImageFont

SEG = pathlib.Path(sys.argv[1]); P = SEG / "panels"; PEOPLE = SEG / "people"; OUT = sys.argv[2]
TR = P / "tracks_NMU"
INK, MUTED = RGBColor(0x1F, 0x23, 0x28), RGBColor(0x5B, 0x66, 0x72)
POCKET_RGB = (0x19, 0x7E, 0xC0)
prs = Presentation(); prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
s = prs.slides.add_slide(prs.slide_layouts[6])            # blank
STEPS = {1: [], 2: [], 3: []}                             # click -> the shapes it brings in
ON_CLICK = STEPS[3]                                       # the rappers + pocket click (the old single click)
fnt = {True: ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial Bold.ttf", 135),
       False: ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial.ttf", 135)}
## text width in inches; Arial metrics stand in for Calibri, which is ~7% narrower, so gaps only grow
width_in = lambda runs, pt: 0.93 * sum(fnt[b].getlength(t) for t, b in runs) / 135 * pt / 72

def text(x, y, w, h, runs, size, font="Calibri", name=None):
    tb = s.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    if name: tb.name = name
    tf = tb.text_frame; tf.word_wrap = True; tf.vertical_anchor = MSO_ANCHOR.TOP
    for a in ("margin_left", "margin_right", "margin_top", "margin_bottom"): setattr(tf, a, 0)
    p = tf.paragraphs[0]
    for t, bold, col in runs:
        r = p.add_run(); r.text = t; f = r.font
        f.size, f.bold, f.name, f.color.rgb = Pt(size), bold, font, col
    return tb

def img(path, x, y, w, h, name, alt):
    pic = s.shapes.add_picture(str(path), Inches(x), Inches(y), Inches(w), Inches(h))
    pic.name = name; pic._element.nvPicPr.cNvPr.set("descr", alt)
    return pic

text(0.6, 0.25, 12.1, 0.55, [("Segmentation: one label per pixel, one label per residue", True, INK)], 28, "Cambria", "title")

M, G = 1.8, 0.1
LX, RX, MY = 0.6, 12.73 - (2 * M + G), 1.18
def pair(x, place, term, coast):
    text(x, 0.8, 2 * M + G, 0.32, [(place, True, INK)], 15, name=f"{coast} heading")
    ## '≈ N-terminus' waits for the peptide (click 2)
    STEPS[2].append(text(x + width_in([(place + "  ", True)], 15), 0.8, 2.5, 0.32, [("≈  " + term, True, INK)], 15,
                         name=f"{coast} heading: {term}"))
    img(P / f"{coast}_sat.png", x, MY, M, M, f"{coast} satellite", f"{coast} coast, true-colour satellite composite")
    STEPS[1].append(img(P / f"{coast}_seg.png", x + M + G, MY, M, M, f"{coast} segmented", f"{coast} coast, land-cover segmentation"))
    text(x, MY + M + 0.04, M, 0.24, [("satellite", False, MUTED)], 11)
    STEPS[1].append(text(x + M + G, MY + M + 0.04, M, 0.24, [("segmented", False, MUTED)], 11, name=f"{coast} segmented caption"))
pair(LX, "West coast", "N-terminus", "west")
pair(RX, "East coast", "C-terminus", "east")

## the rap artists, on click, as zoom insets: a marker on Long Beach (LA) and Coney Island (NYC),
## two callout lines, and a very-high-zoom inset in the map's ocean corner. Satellite inset = USGS
## aerial imagery + the rapper standing on land just behind the beach; segmented inset = NLCD land
## cover in the same classes + his outline as the 'rap artist' class (zoom_insets.py).
from pptx.enum.shapes import MSO_CONNECTOR
Z = SEG / "zoom"; INSET = 0.8; MK = 0.07
## where the beaches sit on the 900-px squared maps (lat/lon -> the crop used for *_seg.png)
def frac(coast, lat, lon):
    if coast == "west": W_, H_, lat1, lon0, top = 1200, 1215, 41, -127, 7
    else:               W_, H_, lat1, lon0, top = 1200, 1270, 45, -79, 35
    return (lon - lon0) / 10, ((lat1 - lat) / 8 * H_ - top) / W_
SITES = [("west", "longbeach", 33.768, -118.170, LX, "left", "Snoop Dogg", "Long Beach, Los Angeles"),
         ("east", "coneyisland", 40.578, -73.982, RX, "right", "The Notorious B.I.G.", "Coney Island, New York")]
def line(x1, y1, x2, y2, rgb, name):
    c = s.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x1), Inches(y1), Inches(x2), Inches(y2))
    c.line.color.rgb = RGBColor(*rgb); c.line.width = Pt(1.0); c.name = name; return c
for coast, place, lat, lon, x_img, side, who, where in SITES:
    fx, fy = frac(coast, lat, lon)
    for kind, x0, rgb in (("sat", x_img, (255, 255, 255)), ("seg", x_img + M + G, (0x1F, 0x23, 0x28))):
        mx, my = x0 + fx * M, MY + fy * M                                 # marker centre
        ix = x0 + 0.03 if side == "left" else x0 + M - INSET - 0.03       # inset in the ocean corner
        iy = MY + M - INSET - 0.03
        ## callout lines from the marker's near corners to the inset's near corners, under the inset
        ex = mx - MK / 2 if side == "left" else mx + MK / 2
        cx = ix + INSET if side == "left" else ix
        ON_CLICK.append(line(ex, my - MK / 2, cx, iy, rgb, f"{who} {kind} callout top"))
        ON_CLICK.append(line(ex, my + MK / 2, cx, iy + INSET, rgb, f"{who} {kind} callout bottom"))
        mk = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(mx - MK / 2), Inches(my - MK / 2), Inches(MK), Inches(MK))
        mk.fill.background(); mk.line.color.rgb = RGBColor(*rgb); mk.line.width = Pt(1.25); mk.shadow.inherit = False
        mk.name = f"{who} {kind} marker"; ON_CLICK.append(mk)
        pic = img(Z / f"{place}_{kind}_inset_labelled.png", ix, iy, INSET, INSET,
                  f"{who} {'' if kind == 'sat' else 'segment '}zoom".replace("  ", " "),
                  f"very high zoom on {where}: " + (f"{who} standing on land just behind the beach" if kind == "sat"
                  else f"land cover with {who}'s outline as the 'rap artist' class"))
        pic.line.color.rgb = RGBColor(*rgb); pic.line.width = Pt(1.0)
        ON_CLICK.append(pic)

GX = LX + 2 * M + G; GW = RX - GX; lx = GX + GW / 2 - 0.62
LEG = [("water", (0x78, 0xB4, 0xDC)), ("forest", (0x2E, 0x7D, 0x32)), ("open land", (0xE9, 0xD8, 0xA6)),
       ("urban", (0xD6, 0x28, 0x28)), ("rap artist", POCKET_RGB)]   # 'bare' taken out by Kevin (PowerPoint, 11-17)
STEPS[1].append(text(lx, MY + 0.08, 1.6, 0.28, [("map classes", True, MUTED)], 11, name="legend title"))
for i, (lab, col) in enumerate(LEG):
    y = MY + 0.42 + i * 0.27 + (0.03 if lab == "rap artist" else 0)   # where Kevin put it
    sq = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(lx), Inches(y + 0.03), Inches(0.22), Inches(0.2))
    sq.name = f"legend {lab}"; sq.fill.solid(); sq.fill.fore_color.rgb = RGBColor(*col)
    sq.line.color.rgb = RGBColor(0xC9, 0xD1, 0xD9); sq.line.width = Pt(0.5); sq.shadow.inherit = False
    tb = text(lx + 0.32, y, 1.3, 0.26, [(lab, lab == "rap artist", INK)], 12, name=f"legend {lab} label")
    STEPS[3 if lab == "rap artist" else 1].extend([sq, tb])

## the analogy: four parts now, the rap-artist part on the click
AY = MY + M + 0.36
## 'beach ≈ cleavage site' taken out by Kevin (PowerPoint, 11-17); the rap-artist part stays at x 6.33, where he left it
base_runs = [("ocean", True, INK), (" ≈ cleavage context      ", False, MUTED), ("land", True, INK), (" ≈ peptide", False, MUTED)]
STEPS[2].append(text(0.6, AY, 9.0, 0.23, base_runs, 13.5, name="analogy"))
## where the first part ends (Arial metrics stand in for Calibri, which is narrower: the gap only grows)
end_in = 6.33 - 0.6
ON_CLICK.append(text(0.6 + end_in, AY, 4.0, 0.32, [("rap artist", True, RGBColor(*POCKET_RGB)), (" ≈ pocket residues", False, MUTED)],
                     13.5, name="analogy: rap artist"))

## 1D: the base figure, and the pocket layer exactly on top of it
w_, h_ = Image.open(f"{TR}_base.png").size
IW = 11.9; IH = IW * h_ / w_; IY = AY + 0.4
STEPS[2].append(img(f"{TR}_base.png", 0.6, IY, IW, IH, "neuromedin U-25 tracks",
    "NMU residues 132-174 around neuromedin U-25 (142-166): relASA, AlphaMissense mean, conservation, and the per-residue "
    "segmentation without pocket residues"))
## two pictures from the one pocket layer, as Kevin split it in PowerPoint: the highlighting in the tracks
## (top 80%) and the with-pocket segmentation row (bottom 20%), so they can be staged separately
CUT = 0.8
hi = img(f"{TR}_pocket.png", 0.6, IY, IW, IH * CUT, "pocket residues",
         "the five pocket residues FRPRN (162-166) highlighted in relASA, AlphaMissense and conservation")
hi.crop_bottom = 1 - CUT
row = img(f"{TR}_pocket.png", 0.6, IY + IH * CUT, IW, IH * (1 - CUT), "pocket residues: segment",
          "the segmentation with pocket residues as a separate segment")
row.crop_top = CUT
ON_CLICK.extend([hi, row])
text(0.6, IY + IH + 0.05, 12.1, 0.34,
     [("Imagery: NASA Blue Marble and MODIS MCD12Q1 land cover (2019, five classes) via NASA GIBS; zooms: USGS aerial imagery "
       "and NLCD 2019 land cover (public domain). Pocket residues: AlphaFold2 model of neuromedin U-25 with NMUR1 (ipTM 0.71). "
       "Snoop Dogg: photo by Glenn Francis, www.PacificProDigital.com, CC BY-SA 4.0. The Notorious B.I.G.: Wikipedia photo "
       "(presumed Lori Shepler / Los Angeles Times, 1997), fair use.", False, MUTED)], 8.5, name="sources")

## ---- the build: three clicks; each brings its shapes in together (PowerPoint "Appear")
NS = "http://schemas.openxmlformats.org/presentationml/2006/main"
ids = iter(range(3, 1000))
def el(tag, **attr):
    e = etree.Element(f"{{{NS}}}{tag}")
    for k, v in attr.items(): e.set(k, str(v))
    return e
def sub(parent, tag, **attr):
    e = el(tag, **attr); parent.append(e); return e
def cond(parent, delay):
    sub(sub(parent, "stCondLst"), "cond", delay=delay)
timing = el("timing"); root = sub(sub(sub(timing, "tnLst"), "par"), "cTn", id=1, dur="indefinite", restart="never", nodeType="tmRoot")
seq = sub(sub(root, "childTnLst"), "seq", concurrent=1, nextAc="seek")
main = sub(seq, "cTn", id=2, dur="indefinite", nodeType="mainSeq")
clicks = sub(main, "childTnLst")
for step in sorted(STEPS):
    c1 = sub(sub(clicks, "par"), "cTn", id=next(ids), fill="hold"); cond(c1, "indefinite")   # waits for a click
    c2 = sub(sub(sub(c1, "childTnLst"), "par"), "cTn", id=next(ids), fill="hold"); cond(c2, 0)
    effects = sub(c2, "childTnLst")
    for i, shp in enumerate(STEPS[step]):
        e = sub(sub(effects, "par"), "cTn", id=next(ids), presetID=1, presetClass="entr", presetSubtype=0, fill="hold",
                grpId=0, nodeType="clickEffect" if i == 0 else "withEffect")
        cond(e, 0)
        st = sub(sub(e, "childTnLst"), "set"); bh = sub(st, "cBhvr")
        t = sub(bh, "cTn", id=next(ids), dur=1, fill="hold"); cond(t, 0)
        sub(sub(bh, "tgtEl"), "spTgt", spid=shp.shape_id)
        an = sub(sub(bh, "attrNameLst"), "attrName"); an.text = "style.visibility"
        sub(sub(st, "to"), "strVal", val="visible")
for evt, lst in (("onPrev", "prevCondLst"), ("onNext", "nextCondLst")):
    cnd = sub(sub(seq, lst), "cond", evt=evt, delay=0); sub(sub(cnd, "tgtEl"), "sldTgt")
bld = sub(timing, "bldLst")
for shp in [sh for step in sorted(STEPS) for sh in STEPS[step]]:
    if shp.shape_type not in (13, 9):                          # not pictures (13) or connectors (9)
        b = sub(bld, "bldP", spid=shp.shape_id, grpId=0)
        if not shp.has_text_frame or not shp.text_frame.text.strip(): b.set("animBg", "1")
sld = s._element
ext = sld.find(f"{{{NS}}}extLst")
(ext.addprevious(timing) if ext is not None else sld.append(timing))

s.notes_slide.notes_text_frame.text = (
  "Two satellite images: the west coast and the east coast.\n"
  "[CLICK 1] Segmentation assigns a class to every pixel: water, forest, open land, city, bare ground.\n"
  "[CLICK 2] Same idea in a precursor, one class per residue: NT-context, peptide, CT-context. West coast = N-terminus: "
  "ocean (context) on the left, land (peptide) on the right; the beach where they meet is the cleavage site. East coast = "
  "C-terminus: land, then ocean.\n"
  "[CLICK 3] Zoom right in on Long Beach and on Coney Island: Snoop Dogg and Biggie are standing on land just behind the "
  "beach, and in the land-cover maps they are their own class - a land class, the way the pocket residues are a class "
  "inside the peptide (the grey band between them and the water is the sand: the beach).\n"
  "Neuromedin U-25 (NMU 142-166): the docked NMUR1 model puts only the C-terminal FRPRN (162-166) in the pocket, 5 of 25 "
  "residues, the known active core. AlphaMissense mean is about 0.85 on those five and 0.1-0.2 on most of the rest of the "
  "peptide; conservation peaks there too. relASA is high across the whole region, so exposure alone does not mark the pocket - "
  "true of the docked peptides generally (pocket vs window median AUC 0.51 for relASA, 0.86 AlphaMissense, 0.77 conservation).")
prs.save(OUT)
print("wrote", OUT); [print(f"  click {k}: {len(v)} shapes: {[sh.name for sh in v]}") for k, v in sorted(STEPS.items())]
print(f"analogy part 2 at x {0.6 + end_in:.2f} in; tracks at y {IY:.2f}; sources end {IY + IH + 0.39:.2f} in")
