"""Digitize Hung Fig 4H,I amounts from the native PDF image, zero-based pixels.

Usage: python3 extract.py path/to/PMC9881137.1.pdf destination
Requires Poppler pdfimages, NumPy and Pillow.
"""
import csv
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile

from PIL import Image
import numpy as np

SHA = "2981c5d1198d26f3bdb3b2c434abc3d778f23f1562e970c29aeac0a5ff3803ae"
# Panel, compartment, form, central row, major ticks at 0,100,200,300 pmol.
# The four horizontal axes have distinct scales. Tiny bars inseparable
# from the vertical axis are not assigned values.
BARS = (
    ("4H","medium","Q",1618,(1350.,1452.5,1555.5,1658.)),
    ("4H","medium","q",1756,(1350.,1452.5,1555.5,1658.)),
    ("4H","cytosol","q",2135,(1348.5,1456.5,1564.5,1673.5)),
    ("4I","medium","Q",1622,(2064.,2173.,2282.5,2392.)),
    ("4I","cytosol","Q",2009,(2062.,2171.5,2280.5,2390.)),
    ("4I","cytosol","Q5MP",2078,(2062.,2171.5,2280.5,2390.)),
)


def extract(pdf,dest):
    if hashlib.sha256(pdf.read_bytes()).hexdigest()!=SHA:
        raise ValueError("Use the specified version of the paper")
    with tempfile.TemporaryDirectory() as work:
        stem = str(Path(work)/"fig")
        subprocess.run(["pdfimages","-f","12","-l","12","-j",pdf,stem],check=True)
        with Image.open(stem+"-000.jpg") as image:
            arr=np.asarray(image.convert("L"))
    if arr.shape!=(3305,2603):
        raise ValueError("Image dimensions differ")
    rows=[]
    for panel,compartment,form,y,ticks in BARS:
        left=int(ticks[0])
        region=arr[y-21:y+22,left:left+335]
        width=(region<165).sum(axis=0)
        # Continuous black segment at least 36 of 43 rows tall.
        end=int(np.flatnonzero(width[4:]<36)[0]+4)
        candidates=np.flatnonzero((width[end:]>=16)&(width[end:]<=29))+end
        cap=(float(np.mean(candidates))+left if len(candidates) and candidates[0]>end+1
             else None)
        right=left+end-.5
        slope,zero=np.polyfit([0.,100.,200.,300.],ticks,1)
        rows.append(dict(
            figure=panel,genotype="WT" if panel=="4H" else "QNG1_KO",Q_nm=250,time_h=24,
            compartment=compartment,form=form,center_y_px=y,axis_px=" ".join(map(str,ticks)),
            px_per_pmol=round(slope,6),zero_px=round(zero,4),end_px=right,cap_px=cap,
            reported_pmol=round((right-zero)/slope,2),
            positive_cap_pmol=round((cap-right)/slope,2) if cap else None,
            two_pixel_pmol=round(2./slope,2)))
    dest.mkdir(exist_ok=True,parents=True)
    with (dest/"lcms.csv").open("w",newline="") as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__=="__main__":
    extract(*map(Path,sys.argv[1:]))
