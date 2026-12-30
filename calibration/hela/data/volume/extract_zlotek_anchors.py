"""Read only the two designated Fig. 1C anchors from the source JPEG.

Usage: python extract_zlotek_anchors.py JCB_201505056_Fig1.jpg
Requires ffmpeg. Pixel-to-axis mapping is estimated from the plot ticks.
"""
import hashlib
import statistics
import subprocess
import sys
from pathlib import Path

source = Path(sys.argv[1])
expected = "fed02640e466e9d27bdc2bd048dff52117aa2da5f1481bd7e4547c2a2d2aa6be"
if hashlib.sha256(source.read_bytes()).hexdigest() != expected:
    raise ValueError("Unexpected source image")
rgb = subprocess.check_output([
    "ffmpeg", "-loglevel", "error", "-i", str(source), "-f", "rawvideo",
    "-pix_fmt", "rgb24", "-"
])
for time_h in (0, 16):
    x = round(473.3 + (time_h + 10) * 3.466)
    ys = []
    for xx in range(x - 1, x + 2):
        for y in range(105, 267):
            offset = 3 * (y * 754 + xx)
            r, g, b = rgb[offset:offset + 3]
            if b > r + 30 and g > r + 20 and b > g + 5:
                ys.append(y)
    if not ys:
        raise ValueError("No blue curve pixels at requested anchor")
    volume = round((266.67 - statistics.median(ys)) * 24.59)
    print(time_h, volume)
