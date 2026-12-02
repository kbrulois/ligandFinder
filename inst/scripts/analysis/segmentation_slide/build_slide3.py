"""Slide 3, appended to the deck: preprocessing = every input gets the same shape.
  build_slide3.py SEG_DIR DECK.pptx      (adds the slide in place)"""
import sys, pathlib
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import MSO_ANCHOR
from PIL import Image
SEG = pathlib.Path(sys.argv[1]); P = SEG / "panels"; DECK = sys.argv[2]
INK, MUTED = RGBColor(0x1F, 0x23, 0x28), RGBColor(0x5B, 0x66, 0x72)
prs = Presentation(DECK); s = prs.slides.add_slide(prs.slide_layouts[6])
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
def img(path, x, y, w, name, alt):
    pw, ph = Image.open(path).size; h = w * ph / pw
    pic = s.shapes.add_picture(str(path), Inches(x), Inches(y), Inches(w), Inches(h))
    pic.name = name; pic._element.nvPicPr.cNvPr.set("descr", alt); return h

text(0.6, 0.25, 12.1, 0.55, [("Preprocessing: every input gets the same shape", True, INK)], 28, "Cambria", "title")
text(0.6, 0.86, 12.1, 0.32, [("Images", True, INK), ("   a CNN's input layer has a fixed shape, so every image is brought to the same resolution and size",
                              False, MUTED)], 15, name="images heading")
h1 = img(P / "prep_images.png", 0.75, 1.24, 11.8, "image preprocessing",
         "one satellite scene cut into equal tiles; one tile split into its red, green and blue channels")
y2 = 1.24 + h1 + 0.15
text(0.6, y2, 12.1, 0.32, [("Sequences", True, INK), ("   one window per candidate end: always 36 residues, the end always at position 28, "
                            "26 channels per residue", False, MUTED)], 15, name="sequences heading")
h2 = img(P / "prep_sequences.png", 0.75, y2 + 0.36, 11.8, "sequence preprocessing",
         "NPY (97 aa), NMU (174 aa) and KNG1 (644 aa), each with the same 36-residue C-terminal window at a known C end; "
         "the three windows aligned, the end at position 28 in each; the NMU window enlarged with its 26 channels by family")
text(0.6, y2 + 0.36 + h2 + 0.06, 12.1, 0.34,
     [("One residue per position, so sequences need no resampling. A window that runs off the mature precursor is padded: every "
       "channel 0, the padding channel 1. The three windows are the curated model's own inputs, checked value for value against "
       "its stored arrays. The deployed arms use 43 channels (AAswap: the 4 AA properties become a 21-letter one-hot) or 37 "
       "(ESM-C: padding + 36 principal components).", False, MUTED)], 9, name="footnote")

s.notes_slide.notes_text_frame.text = (
  "This step is called preprocessing, or input standardisation. A CNN's first layer expects one fixed input shape. "
  "For images that means resampling every scene to the same resolution, so a beach is the same number of pixels "
  "everywhere, and cutting it into tiles of the same size. Each pixel then carries 3 numbers, red, green and blue, "
  "or 1 for greyscale.\n"
  "We do the same for proteins. A precursor can be 97 residues long like NPY or 644 like kininogen, but every candidate "
  "C end gets exactly the same window: 36 residues, with the end always at position 28 - 27 residues before it, 8 after. "
  "That fixed anchor is what lets the network learn position: column 28 always means 'the residue that would be the end'. "
  "Sequence has a natural resolution, one residue per position, so there is nothing to resample; where a window runs off "
  "the precursor, the positions are padding.\n"
  "The big difference from images is depth: instead of 3 colour channels, every residue carries 26 - conservation, "
  "AlphaMissense, solvent exposure, secondary structure, backbone angles, hydrogen-bond energies and amino-acid "
  "properties - all on the same 0 to 1 scale.")
prs.save(DECK); print("slide 3 added | slides:", len(prs.slides), f"| footnote ends {y2 + 0.36 + h2 + 0.4:.2f} in")
