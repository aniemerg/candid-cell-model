"""Digitize held Burtnyak SI Fig S10A–C with the S9 estimator.

Run python3 extract_s10.py source.pdf output. The public PDF is read
at native raster resolution. No concentration is imputed for a missing
marker. Coordinates use upper left origin and zero-based pixel centers.
"""
import argparse
import csv
import hashlib
import math
from pathlib import Path
import subprocess
import tempfile

from PIL import Image

from extract_s9 import marker_center
from extract_s9_apb import DOSES, integrated, ratio

SHA = "ddaa0578871356a2a42c5c0fd69728ea99c27e39a7face179204ce6d04ad1657"
# x=1,1000 nM and y=.01,1000 pmol, respectively. Each axis read separately.
AXES = {
    ("WT","medium"):(371.,646.,727.5,544.5),
    ("SLC35F2_KO","medium"):(807.,1082.5,727.5,544.5),
    ("WT","cytosol"):(365.,639.5,966.5,783.5),
    ("SLC35F2_KO","cytosol"):(812.,1086.5,966.5,783.5),
}
SERIES = {
    ("WT","medium","Q"):[(5,435,648),(10,463,635),(25,499,618),(100,555,581),(250,591,563)],
    ("WT","medium","q"):[(25,499,613),(100,555,586),(250,591,584)],
    ("SLC35F2_KO","medium","Q"):[(5,871,619),(10,899,605),(25,935,593),(100,990,569),(250,1027,558)],
    ("WT","cytosol","q"):[(5,430,938),(10,457,930),(25,493,877),(100,549,864),(250,585,866)],
    ("WT","cytosol","Q"):[(5,430,945),(10,457,936),(25,493,924),(100,549,881),(250,585,846)],
    ("WT","cytosol","Q5MP"):[(10,457,941),(25,493,919),(100,549,861),(250,585,830)],
    ("SLC35F2_KO","cytosol","Q"):[(10,904,959),(25,940,954),(100,995,937),(250,1032,926)],
    ("SLC35F2_KO","cytosol","q"):[(100,995,943),(250,1032,937)],
}
# Upper (modified) and lower (G34) bands. The His blot also has a
# faint intermediate stripe, evaluated separately as a possible nuisance.
LANES = [456,496,536,574,610,646,681,716,753]
BANDS = {
    "Asn":([201,201,200,197,195,192,189,188,190],
           [231,235,233,231,229,229,227,227,228],[(170,175),(244,249)]),
    "His":([290,290,288,284,283,282,281,283,283],
           [327,328,325,322,322,322,322,322,322],[(262,267),(337,341)]),
}
STRIPE = [309,311,306,306,303,304,303,303,302]


def amounts(image, dest):
    with (dest/"s10_lcms.csv").open("w", newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(["figure","genotype","compartment","analyte","added_Q_nM","time_h",
                         "reported_pmol","marker_x_px","marker_y_px","overlap"])
        for (g,comp,m),items in SERIES.items():
            a,b,lo,hi=AXES[g,comp]
            for dose,x,y in items:
                cx,cy=marker_center(image,m,x,y)
                expected=a+(b-a)*math.log10(dose)/3
                if abs(cx-expected)>3:
                    raise ArithmeticError("Marker position and dose disagree")
                value=10**(-2.+5.*(lo-cy)/(lo-hi))
                overlap=any(gg==g and cc==comp and mm!=m and dd==dose and abs(yy-y)<=7
                            for (gg,cc,mm), markers in SERIES.items() for dd,xx,yy in markers)
                writer.writerow(["S10B" if g=="WT" else "S10C",g,comp,m,dose,48,
                                 f"{value:.4g}", f"{cx:.2f}", f"{cy:.2f}", int(overlap)])


def bands(gray, dest):
    with (dest/"s10_apb.csv").open("w",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(["figure","genotype","tRNA","added_Q_nM","time_h","apparent_Q_fraction",
                        "sensitivity_low","sensitivity_high","stripe_as_G","q_signal","g_signal","stripe"])
        for name,(upper,lower,rows) in BANDS.items():
            for i,(dose,x) in enumerate(zip(DOSES,LANES)):
                def area(y,h=6,offset=0):
                    return integrated(gray,x,13,y,h,rows,offset)
                q=area(upper[i])
                g=area(lower[i])
                nuisance=area(STRIPE[i],5) if name=="His" else 0.
                alt=[ratio(area(upper[i],h,offset),area(lower[i],h,offset))
                     for h in (4,6,8) for offset in (-3,0,3)]
                valid=[v for v in alt if v is not None]
                writer.writerow(["S10A","WT",name,dose,48,
                                 f"{ratio(q,g):.4f}",f"{min(valid):.4f}",f"{max(valid):.4f}",
                                 f"{ratio(q,max(g,0.)+max(nuisance,0.)):.4f}",
                                 round(q),round(g),round(nuisance)])


def main(pdf,dest):
    if hashlib.sha256(pdf.read_bytes()).hexdigest()!=SHA:
        raise ValueError("Unexpected supplementary PDF")
    dest.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory() as tmp:
        prefix=str(Path(tmp)/"img")
        subprocess.run(["pdfimages","-f","13","-l","13","-png",pdf,prefix],check=True)
        with Image.open(prefix+"-000.png") as image, Image.open(prefix+"-001.png") as mask:
            if image.size!=(1199,1030) or mask.size!=image.size:
                raise ValueError("Unexpected raster geometry")
            # All markers and band windows lie within the opaque raster.
            amounts(image.convert("RGB"),dest)
            bands(image.convert("L"),dest)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("pdf",type=Path)
    p.add_argument("dest",type=Path)
    args=p.parse_args()
    main(args.pdf,args.dest)
