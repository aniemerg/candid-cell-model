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

def release(source):
    """Digitize Fig. 1C after freeze and score held points without refitting."""
    import hashlib
    import statistics
    import subprocess
    source = Path(source)
    expected = "fed02640e466e9d27bdc2bd048dff52117aa2da5f1481bd7e4547c2a2d2aa6be"
    if hashlib.sha256(source.read_bytes()).hexdigest() != expected:
        raise ValueError("Unexpected source image")
    rgb = subprocess.check_output(["ffmpeg", "-loglevel", "error", "-i", str(source),
                                    "-f", "rawvideo", "-pix_fmt", "rgb24", "-"])
    data = []
    for step in range(49):
        t = step / 2
        if t in (0, 16) or 18 <= t <= 21:
            continue
        x = round(473.3 + (t + 10)*3.466)
        ys = []
        for xx in range(x-1, x+2):
            for y in range(105, 267):
                j = 3*(y*754+xx)
                r, g, b = rgb[j:j+3]
                if b > r+30 and g > r+20 and b > g+5:
                    ys.append(y)
        if len(ys) < 3:
            continue
        volume = (266.67-statistics.median(ys))*24.59/1000
        side = "mother" if t < 18 else "daughter"
        data.append((t, side, volume, volume if side == "mother" else 2*volume))
    out = ROOT / "outputs/volume"
    out.mkdir(parents=True, exist_ok=True)
    with (out / "digitized.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(("figure_time_h", "observed_side", "observed_pL", "combined_pL_equal_split"))
        w.writerows(data)
    scores = []
    for mode in MODES:
        for water in (False, True):
            law = VolumeLaw(mode=mode)
            errors = [abs(law.combined_pl(t, water)-combined)/combined
                      for t, side, v, combined in data]
            scores.append((mode, water, len(errors), sum(errors)/len(errors)))
    with (out / "scores.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(("mode", "water", "n_graph_points", "mean_absolute_relative_error"))
        w.writerows(scores)

def freeze_rounding_diagnostic():
    """Freeze rounding-aligned shape before releasing the nonadherent cohort."""
    from dataclasses import asdict
    from runs.hela.volume import MitoticWater
    law = MitoticWater()
    out = FROZEN / "rounding.json"
    out.write_text(json.dumps({
        "parameters": asdict(law),
        "basis": "Fig 1F annotated 39 min rise; Fig 1H amplitude 20.7%; approximate fall 90 min",
        "comparison": "Fig 1F exploratory, same publication; Fig 2B nonadherent HeLa n=14 N=3 reserved curve",
        "limitation": "Amplitude of nonadherent Fig 2C already published as 17.49%; timing trace unseen"
    }, indent=2) + "\n")

def rounding_diagnostic(source):
    """Approximate Fig. 1F landmarks. Descriptive only, with no fitted score."""
    import hashlib
    import statistics
    import subprocess
    from runs.hela.volume import MitoticWater
    source = Path(source)
    if hashlib.sha256(source.read_bytes()).hexdigest() != "fed02640e466e9d27bdc2bd048dff52117aa2da5f1481bd7e4547c2a2d2aa6be":
        raise ValueError("Unexpected source image")
    rgb = subprocess.check_output(["ffmpeg", "-loglevel", "error", "-i", str(source),
                                    "-f", "rawvideo", "-pix_fmt", "rgb24", "-"])
    # Approximate graphical guide positions for the black mean curve in Fig. 1F.
    guides = [(0, 610), (39, 539), (60, 552), (90, 575), (120, 594)]
    volumes = []
    for t, guide in guides:
        x = round(119.25 + .424*t)
        ys = []
        for xx in range(x-1, x+2):
            for y in range(round(guide)-4, round(guide)+5):
                i = 3*(y*754+xx)
                r, g, b = rgb[i:i+3]
                if max(r,g,b) < 95 and max(r,g,b)-min(r,g,b) < 25:
                    ys.append(y)
        if not ys:
            raise ValueError(f"No mean-curve pixels at {t} min")
        volumes.append((t, (4000+(631.5-statistics.median(ys))*10.1)/1000))
    baseline = volumes[0][1]
    out = ROOT / "outputs/volume/rounding_diagnostic.csv"
    with out.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(("minutes_from_rounding", "approx_volume_pL", "observed_ratio",
                    "original_water_only_ratio", "revised_water_only_ratio"))
        for t, v in volumes:
            w.writerow((t, v, v/baseline,
                        1+VolumeLaw().water_fraction(19+t/60),
                        1+MitoticWater().fraction(t)))

def release_nonadherent(source):
    """Graphical transfer to Fig. 2B after the rounding law was frozen."""
    import hashlib
    import statistics
    import subprocess
    from runs.hela.volume import MitoticWater
    source = Path(source)
    if hashlib.sha256(source.read_bytes()).hexdigest() != "50a021d1e8e4ac818db160548397b64bb5d1c86a8e7e82dd36f088c8f6793a53":
        raise ValueError("Unexpected Fig. 2 image")
    rgb = subprocess.check_output(["ffmpeg", "-loglevel", "error", "-i", str(source),
                                    "-f", "rawvideo", "-pix_fmt", "rgb24", "-"])
    # Graphical guides select the mean line and avoid annotations.
    guides = [(0,140), (20,91), (40,69), (54,65), (75,88),
              (105,110), (150,145), (200,144)]
    def guide(t):
        for (a, ya), (b, yb) in zip(guides, guides[1:]):
            if a <= t <= b:
                return ya+(yb-ya)*(t-a)/(b-a)
        raise ValueError(t)
    rows = []
    for t in range(0, 201, 10):
        x = round(438 + .53*t)
        g = guide(t)
        ys = []
        for xx in range(x-1, x+2):
            for y in range(round(g)-6, round(g)+7):
                i = 3*(y*738+xx)
                r, c, b = rgb[i:i+3]
                if max(r,c,b) < 110 and max(r,c,b)-min(r,c,b) < 30:
                    ys.append(y)
        if not ys:
            continue
        volume = 5000+(169-statistics.median(ys))*12.5
        rows.append((t, volume))
    baseline = rows[0][1]
    peak = max(v for _, v in rows)
    amplitude = peak/baseline-1
    law = MitoticWater()
    table = [(t,v,v/baseline,(v-baseline)/(peak-baseline),1+law.fraction(t),
              law.fraction(t)/law.amplitude) for t,v in rows]
    out = ROOT / "outputs/volume"
    with (out/"nonadherent.csv").open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(("figure_time_min","digitized_volume_um3","observed_ratio",
                    "observed_shape_peak_normalized","predicted_ratio","predicted_shape_peak_normalized"))
        w.writerows(table)
    timing_error = sum(abs(r[3]-r[5]) for r in table if r[0] > 0)/sum(r[0]>0 for r in table)
    (out/"nonadherent_summary.json").write_text(json.dumps({
        "observed_graphical_amplitude": amplitude,
        "published_amplitude": .1749, "published_sem": .0088,
        "predicted_amplitude": law.amplitude,
        "published_amplitude_difference": law.amplitude-.1749,
        "observed_annotated_peak_min": 54, "predicted_peak_min": law.rise_min,
        "peak_time_difference_min": law.rise_min-54,
        "shape_mean_absolute_error": timing_error,
        "origin": "Fig 2B plotted zero; event alignment for prerounded cells uncertain",
        "interpretation": "Graphical guided extraction, 10 min grid; normalized mean volume includes growth. Same paper, distinct condition, n=14 N=3. Published amplitude already known."
    },indent=2)+"\n")
