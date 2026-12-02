"""Approximate render of a python-pptx slide: pictures exact, text with Arial/Times stand-ins."""
import sys, io
from pptx import Presentation
from pptx.util import Emu
from PIL import Image, ImageDraw, ImageFont
import os
prs = Presentation(sys.argv[1]); S = int(os.environ.get('PPI', 150)) / 914400
W, H = int(prs.slide_width * S), int(prs.slide_height * S)
img = Image.new("RGB", (W, H), "white"); d = ImageDraw.Draw(img)
F = {("Cambria", True): "/System/Library/Fonts/Supplemental/Times New Roman Bold.ttf",
     ("Calibri", True): "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
     ("Calibri", False): "/System/Library/Fonts/Supplemental/Arial.ttf"}
over = []
HIDE = set(filter(None, os.environ.get('HIDE', '').split('|')))
for sh in prs.slides[int(os.environ.get('SLIDE', 1)) - 1].shapes:
    if sh.name in HIDE: continue
    x, y, w, h = (int(v * S) for v in (sh.left, sh.top, sh.width, sh.height))
    if sh.shape_type == 13:
        pic = Image.open(io.BytesIO(sh.image.blob)).convert("RGBA")
        cl, ct, cr, cb = sh.crop_left, sh.crop_top, sh.crop_right, sh.crop_bottom      # honour picture cropping
        pic = pic.crop((int(cl * pic.width), int(ct * pic.height), int((1 - cr) * pic.width), int((1 - cb) * pic.height)))
        pic = pic.resize((w, h), Image.LANCZOS); img.paste(pic, (x, y), pic)
        try:
            if sh.line.fill.type == 1: d.rectangle([x, y, x + w, y + h], outline=tuple(sh.line.color.rgb), width=2)
        except Exception: pass
    elif sh.has_text_frame and sh.text_frame.text.strip():
        cx, cy = x, y
        for r in sh.text_frame.paragraphs[0].runs:          # word-wrapped like the text box
            f = ImageFont.truetype(F.get((r.font.name, bool(r.font.bold)), F[("Calibri", False)]), int(r.font.size.pt * 150 / 72 * 0.92))
            col = tuple(r.font.color.rgb) if r.font.color and r.font.color.rgb else (0, 0, 0)
            lh = int(r.font.size.pt * 150 / 72 * 1.2)
            for wd in r.text.split(" "):
                tok = wd + " "
                if cx + f.getlength(wd) > x + w and cx > x: cx, cy = x, cy + lh
                d.text((cx, cy), tok, font=f, fill=col); cx += int(f.getlength(tok))
        if cy + lh > y + h + 2: over.append((sh.name, round((cy + lh - y - h) / 150, 2)))
    elif sh.shape_type == 9:                                   # connector: a straight line
        bx, by, ex, ey = (int(v * S) for v in (sh.begin_x, sh.begin_y, sh.end_x, sh.end_y))
        d.line([bx, by, ex, ey], fill=tuple(sh.line.color.rgb), width=2)
    else:
        try: fill = tuple(sh.fill.fore_color.rgb)
        except Exception: fill = None                           # no fill: outline only
        try: edge = tuple(sh.line.color.rgb)
        except Exception: edge = (201, 209, 217)
        d.rectangle([x, y, x + w, y + h], fill=fill, outline=edge, width=2 if fill is None else 1)
img.save(sys.argv[2]); print("preview", img.size, "| text wider than its box (in):", over or "none")
