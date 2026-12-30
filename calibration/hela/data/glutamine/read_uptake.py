"""Reproduce approximate Fig 3d untreated HeLa heights from the published PDF.

Download https://pdfs.semanticscholar.org/4faf/2a46464a3b450de46e096fd04a9637f9f6b7.pdf
and render page 4 at 2400 px tall with pdftoppm -f 4 -l 4 -scale-to 2400
-png -singlefile input.pdf page. Run with the PNG path as the first argument.
The pixel coordinates are specific to this rendering. They carry plotting
and image-reading uncertainty of roughly 0.1 nmol/(10^6 cells min).
"""
import sys
from PIL import Image

image = Image.open(sys.argv[1]).convert("L")
if image.size != (1697, 2400):
    raise ValueError("Expected 1697 x 2400 page")
# Baseline and 4-unit tick estimated from the left/right Fig 3d axes.
baseline, top_tick = 1864, 1722
for label, x in [("21% O2", 975), ("1% O2", 1240)]:
    # First dark bar pixel with sustained fill below the cap.
    ys = [
        y for y in range(1800, baseline - 2)
        if all(image.getpixel((x, y + d)) < 80 for d in range(12))
    ]
    print(label, round(4 * (baseline - min(ys)) / (baseline - top_tick), 2))
