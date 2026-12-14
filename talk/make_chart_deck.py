import sys
from pptx import Presentation
from pptx.util import Emu
from PIL import Image

SLIDE_W, SLIDE_H = Emu(12192000), Emu(6858000)   # 16:9
prs = Presentation()
prs.slide_width, prs.slide_height = SLIDE_W, SLIDE_H
blank = prs.slide_layouts[6]
MARGIN = 0.04

for path in sys.argv[1:-1]:
    s = prs.slides.add_slide(blank)
    w, h = Image.open(path).size
    avail_w, avail_h = SLIDE_W * (1 - 2*MARGIN), SLIDE_H * (1 - 2*MARGIN)
    scale = min(avail_w / w, avail_h / h)
    nw, nh = int(w * scale), int(h * scale)
    s.shapes.add_picture(path, int((SLIDE_W - nw)/2), int((SLIDE_H - nh)/2),
                         Emu(nw), Emu(nh))
prs.save(sys.argv[-1])
print("wrote", sys.argv[-1], len(prs.slides.__iter__.__self__._sldIdLst), "slides")
