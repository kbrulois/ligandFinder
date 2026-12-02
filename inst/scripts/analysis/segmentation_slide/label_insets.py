"""Burn the place name into each zoom inset (white on the dark ocean, ink on the light water class).
  label_insets.py SEG_DIR"""
import sys, pathlib
from PIL import Image, ImageDraw, ImageFont
Z = pathlib.Path(sys.argv[1]) / "zoom"
F = ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial Bold.ttf", 118)
for place, label in (("longbeach", "Long Beach"), ("coneyisland", "Coney Island")):
    for kind, col in (("sat", (255, 255, 255)), ("seg", (31, 35, 40))):
        im = Image.open(Z / f"{place}_{kind}_inset.png").convert("RGB"); d = ImageDraw.Draw(im)
        d.text((34, im.height - 150), label, font=F, fill=col); im.save(Z / f"{place}_{kind}_inset_labelled.png")
print("labelled insets written")
