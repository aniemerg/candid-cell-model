"""Freeze volume forecasts using only two Fig. 1C anchors and published swelling.

Run with python -B -m calibration.hela.volume. No held curve is read.
"""
import csv
import json
from dataclasses import asdict
from pathlib import Path

from runs.hela.volume import VolumeLaw

ROOT = Path(__file__).resolve().parent
FROZEN = ROOT / "frozen/volume"
MODES = ("constant", "linear", "exponential", "balanced", "duration")


def freeze():
    FROZEN.mkdir(parents=True, exist_ok=True)
    laws = {mode: VolumeLaw(mode=mode) for mode in MODES}
    with (FROZEN / "forecast.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(("mode", "age_h", "combined_volume_pL", "no_water_pL",
                    "one_daughter_pL_if_equal", "fixed_amount_concentration_ratio"))
        for mode, law in laws.items():
            for i in range(97):
                t = i/4
                v = law.combined_pl(t)
                w.writerow((mode, t, v, law.combined_pl(t, False),
                            v/2 if t >= law.division_h else "", law.concentration_ratio(t)))
    (FROZEN / "settings.json").write_text(json.dumps({
        "laws": {name: asdict(law) for name, law in laws.items()},
        "source": "Fig 1C graphical anchors t=0,16 only; Fig 1H swelling amplitude",
        "alignment": "t=0 near birth; nominal division 20h, assumed rounding at 19h",
        "water": "assumed smooth rise to peak at 19.6h then fall to division",
        "comparisons": "Exclude anchors 0 and 16h. After division compare summed daughters, or divide by 2 only under equal partition. No fit to held curve.",
        "limitations": "One graph-digitized example; unknown timing, partition and pixel error. No shared protein-to-water calibration. Fixed-amount concentration ratio assumes constant cytosolic fraction of whole volume."
    }, indent=2) + "\n")


if __name__ == "__main__":
    freeze()
