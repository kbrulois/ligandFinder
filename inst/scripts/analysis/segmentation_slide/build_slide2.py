"""Slide 2, appended to the deck build_slide.py writes: anchored windows, 2D and 1D.
  build_slide2.py SEG_DIR DECK.pptx      (adds the slide in place)"""
import sys, pathlib
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import MSO_ANCHOR
SEG = pathlib.Path(sys.argv[1]); P = SEG / "panels"; DECK = sys.argv[2]
INK, MUTED = RGBColor(0x1F, 0x23, 0x28), RGBColor(0x5B, 0x66, 0x72)
prs = Presentation(DECK)
s = prs.slides.add_slide(prs.slide_layouts[6])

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
    pic.name = name; pic._element.nvPicPr.cNvPr.set("descr", alt); return pic

text(0.6, 0.25, 12.1, 0.55, [("Anchored windows: a positive only when the anchor sits on the end", True, INK)], 28, "Cambria", "title")

text(0.6, 0.85, 12.1, 0.32, [("2D", True, INK), ("   three windows over the east-coast segmentation", False, MUTED)], 15, name="2D heading")
img(P / "east_overview_windows.png", 0.6, 1.22, 2.65, 2.65, "east coast with windows",
    "east-coast land-cover segmentation with three windows on the northern Jersey Shore")
img(P / "east_windows.png", 3.55, 1.22 + (2.65 - 1.6) / 2, 9.1, 1.6, "three map windows",
    "map windows shifted west (anchor on land), anchored on the coast (anchor on the beach), shifted east (anchor in the ocean)")

text(0.6, 4.05, 12.1, 0.32, [("1D", True, INK), ("   C-terminal windows over NMU, as the model builds them: 36 residues, the end at position 28",
                              False, MUTED)], 15, name="1D heading")
img(P / "nmu_overview_windows.png", 0.6, 4.45 + (2.35 - 1.31) / 2, 2.65, 2.65 * 1.35 / 2.7, "NMU with windows",
    "NMU residues 120-180 with the three windows as brackets")
img(P / "nmu_windows.png", 3.55, 4.45, 9.1, 2.35, "three NMU windows",
    "NMU C-terminal windows anchored at residue 160 (-6), 166 (the C end of neuromedin U-25) and 172 (+6)")

text(0.6, 6.98, 12.1, 0.3,
     [("Map: MODIS MCD12Q1 land cover (IGBP, 2019) via NASA GIBS, northern Jersey Shore (lat 39.6-40.4, lon -74.0). "
       "Windows shift by 1/6 of their width in 2D and by 6 of 36 residues in 1D. Residue labels as in lf_pepend_labels: "
       "outside the mature precursor (here past residue 174) is padding.", False, MUTED)], 9, name="sources")

s.notes_slide.notes_text_frame.text = (
  "The model never sees a whole precursor at once. It scores one window per candidate anchor and asks a single question: "
  "is there a peptide end at the anchor? The map version: put the anchor on the beach and the answer is yes; slide the "
  "window a little inland or out to sea and it is no, even though the picture inside the window barely changes.\n"
  "Same for NMU. The C-terminal window is 36 residues with the end at position 28. Anchored on N166, the last residue of "
  "neuromedin U-25, the target is 1. Six residues earlier (F160, inside the peptide) or six later (G172, in the CT-context, "
  "and the window now runs past the end of the precursor into padding), the target is 0.\n"
  "Each residue keeps its own label in every window; only its position moves. These near-end windows are the hard "
  "negatives: to reject them the score has to know WHERE in the window each class sits, which is why the window head is "
  "position-aware (the linear head) rather than a pool over positions.")
prs.save(DECK); print("slide 2 added:", DECK, "| slides:", len(prs.slides))
