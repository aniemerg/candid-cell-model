"""Read Fig. 3a,b,d coordinates from the public source PDF's Cairo SVG.

Usage: pdftocairo -f 7 -l 7 -svg hant.pdf hant.svg
       python3 extract_fig3.py hant.svg
Writes fig3.csv alongside this script. Source and limitations in README.md.
Cairo path indices are checked against expected coordinates to detect changes
in conversion. No source figure is distributed in this directory.
"""
import csv
import re
import sys
from pathlib import Path
import xml.etree.ElementTree as ET

root = ET.parse(sys.argv[1]).getroot()
elements = list(root)
number = r'[-+]?(?:\d*\.\d+|\d+\.?\d*)(?:[eE][-+]?\d+)?'


def bounds(i):
    e = elements[i]
    assert e.tag.endswith('path'), (i, e.tag)
    transform = list(map(float, re.findall(number, e.get('transform', 'matrix(1,0,0,1,0,0)'))))
    assert len(transform) == 6, (i, transform)
    a, b, c, d, tx, ty = transform
    values = list(map(float, re.findall(number, e.get('d', ''))))
    assert len(values) % 2 == 0
    points = [(a*x+c*y+tx, b*x+d*y+ty) for x,y in zip(values[::2], values[1::2])]
    return min(x for x,y in points), min(y for x,y in points), max(x for x,y in points), max(y for x,y in points)


def check(i, x):
    box = bounds(i)
    assert abs((box[0]+box[2])/2-x) < 0.5, (i, box, x)
    return box


def center_y(i, x):
    _, y0, _, y1 = check(i, x)
    return (y0+y1)/2


def top_y(i, x):
    return check(i, x)[1]


def mean_sem(y, cap, baseline, scale):
    mean = (baseline-y)/scale
    sem = None if cap is None else max(0, (y-cap)/scale)
    return mean, sem


rows = []
def add(panel, condition, treatment, start, end, value, sem, unit, error, note=''):
    rows.append(dict(panel=panel, condition=condition, treatment=treatment,
                     start_h=start, end_h=end, mean=round(value, 3),
                     sem='' if sem is None else round(sem, 3), unit=unit,
                     reading_error=error, note=note))

# Axis ticks are paths 6 and 11 (0 and 10), 66 and 70 (0 and 2),
# 111 and 116 (0 and 10). Use tick centers rather than stroke edges.
def line_y(i):
    box = bounds(i)
    return (box[1]+box[3])/2

base_a, scale_a = line_y(6), (line_y(6)-line_y(11))/10
for condition, paths in [('CTRL', [(17,148.16),(18,198.55),(19,248.96)]),
                         ('GLN', [(41,148.16),(43,198.55),(45,248.96)])]:
    for h,(i,x) in zip((0,24,48), paths):
        y = center_y(i,x)
        cap = line_y(14) if i == 19 else None
        v,s = mean_sem(y,cap,base_a,scale_a)
        add('3a',condition,'none',h,h,v,s,'protein content folds',0.02,
            'Only isolated visible SEM extracted' if s is not None else 'SEM unresolved')

base_b, scale_b = line_y(66), (line_y(66)-line_y(70))/2
for condition, start, end, i, cap, x in [
    ('CTRL',0,24,55,57,378.14),('GLN',0,24,58,60,410.17),
    ('CTRL',24,48,61,63,474.27)]:
    v,s = mean_sem(top_y(i,x),bounds(cap)[1],base_b,scale_b)
    add('3b',condition,'none',start,end,v,s,'lactate change/protein folds',0.015)
add('3b','GLN','none',24,48,0,None,'lactate change/protein folds',0.015,
    'No visible bar above zero; clipped or zero, underlying sign and SEM unresolved')

base_d, scale_d = line_y(111), (line_y(111)-line_y(116))/10
for condition, treatment, i, cap, x in [
    ('CTRL','DMSO',92,94,322.76),('GLN','DMSO',101,103,349.97),
    ('CTRL','oligomycin 1 uM',95,97,395.60),('GLN','oligomycin 1 uM',104,None,422.89),
    ('CTRL','oligomycin 2.5 uM',98,100,468.52),('GLN','oligomycin 2.5 uM',106,108,495.81)]:
    v,s = mean_sem(top_y(i,x),None if cap is None else bounds(cap)[1],base_d,scale_d)
    add('3d',condition,treatment,'','',v,s,'uM/u g protein',0.05,
        'SEM unresolved' if s is None else '')

out = Path(__file__).with_name('fig3.csv')
with out.open('w',newline='') as f:
    w = csv.DictWriter(f,fieldnames=rows[0].keys())
    w.writeheader()
    w.writerows(rows)
