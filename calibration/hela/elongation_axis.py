"""Extend unchanged POLR2A forecasts past 150 s after correcting axis metadata.

The original grid remains untouched. The source crop identifies 300 s
as the end of the FRAP axis. Report the first 150 s and full cover
separately. The late points are an extension of the same parameters.
"""
from dataclasses import replace
import json

import numpy as np

from .elongation_revision import LOCK,REVISED,POLR2A,from_fit
from .measures import FROZEN,write,read,write_json,digest

EXT=FROZEN/"elongation_axis"


def extend(folder=EXT):
    orig=json.loads((LOCK/"settings.json").read_text())
    rev=json.loads((REVISED/"settings.json").read_text())
    t=np.arange(0.,301.,2.)
    predictions={}
    for name,(v,tag,tunnel,floor) in orig["cases"].items():
        predictions[name]=replace(POLR2A,tag_aa=tag,emergence_aa=tunnel).recovery(t,v,floor)
    for model in rev["models"]:
        predictions[model["model"]]=from_fit(POLR2A,t,model)
    for source in (LOCK,REVISED):
        for row in read(source/"prediction.csv"):
            if row["construct"]!="POLR2A":
                continue
            calculated=predictions[row["model"]][int(float(row["time_s"])/2)]
            if abs(calculated-float(row["prebleach_fraction"]))>6.e-10:
                raise ValueError("Prediction changed on original support")
    rows=[dict(construct="POLR2A",model=k,time_s=s,prebleach_fraction=v)
          for k,x in predictions.items() for s,v in zip(t,x,strict=True)]
    write(folder/"prediction.csv",rows)
    write_json(folder/"settings.json",dict(
        reason="Source axis correction from 150 s to 300 s. Parameters unchanged. "
               "First 150 s primary and extension reported separately. Extraction agent saw plot.",
        original=orig["prediction_sha256"],revised=rev["prediction_sha256"],
        prediction_sha256=digest(folder/"prediction.csv")))


if __name__=="__main__":
    extend()
