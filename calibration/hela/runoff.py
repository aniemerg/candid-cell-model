"""Transfer elongation rates to Wang et al. before reading HHT runoff."""

import json

import numpy as np

from .measures import FROZEN, digest, write, write_json
from runs.hela.elongation import Reporter

LOCK = FROZEN / "runoff"
TAILS = {"ODC": 461.0, "BFP": 694.0, "MBP": 844.0}
TAG = 571.0


def forecast(folder=LOCK):
    first = json.loads((FROZEN / "elongation/settings.json").read_text())["cases"]
    kin = json.loads((FROZEN / "elongation_revision/settings.json").read_text())["models"]
    speeds = {k: first[k][0] for k in ("current", "capacity_bound", "polysome_speed", "slow")}
    speeds.update(
        {
            r["model"]: r["speed_aa_s"]
            for r in kin
            if r["model"] in ("optical_offset", "exchange_300s")
        }
    )
    times = np.arange(0.0, 501.0, 2.0)
    series = []
    metrics = []
    for label, tail in TAILS.items():
        for name, v in speeds.items():
            for variant, tag, delay in (
                ("nominal", TAG, 0.0),
                ("delayed", TAG, 30.0),
                ("short_tag", 456.0, 0.0),
                ("long_tag", 710.0, 0.0),
            ):
                length = tail + tag
                x = np.maximum(times - delay, 0.0)
                r = Reporter(tail, tag)
                y = r.runoff(x, v)
                flat = np.maximum(0.0, 1.0 - v * x / length)
                metrics.append(
                    dict(
                        construct=label,
                        rate=name,
                        geometry=variant,
                        length_aa=length,
                        speed_aa_s=v,
                        delay_s=delay,
                        transit_s=length / v,
                        fall_duration_s=(length - tag / 2.0) / v,
                        slope_s_per_aa=1.0 / v,
                        first_to_last_s=length / v + delay,
                        t50_s=np.interp(0.5, y[::-1], times[::-1]),
                    )
                )
                series.extend(
                    dict(
                        construct=label, rate=name, geometry=variant, time_s=t, tagged=z, uniform=zz
                    )
                    for t, z, zz in zip(times, y, flat, strict=True)
                )
    write(folder / "times.csv", metrics)
    write(folder / "prediction.csv.gz", series)
    write_json(
        folder / "settings.json",
        dict(
            study="https://doi.org/10.1016/j.cell.2016.04.040",
            target="Wang et al. Cell 2016 Fig S3 HeLa. Mean normalized GFP signals after Homo "
            "for ODC, ODC with TagBFP or MBP if present. Transfer of transit slopes.",
            assumptions="24xV4 estimated 571 aa, ODC 461 aa, TagBFP 233 aa, MBP midpoint 383 aa. "
            "No sequence reconstruction. Instantaneous block on application. "
            "Sensitivity 30 s common delay and short or long tag. See data/runoff.",
            rates=speeds,
            primary="polysome_speed",
            comparison="current",
            scoring="Average absolute error relative to initial signal on a common time grid "
            "over the first 250 s after addition. Use identified observed timestamps and "
            "average reporters equally. Report 50% times and full trace in parallel. "
            "For summary transit durations compare L/v and duration from reciprocal "
            "late slope. For length series use predicted differences ΔL/v. If plotted "
            "coding lengths are available score these as a second, conditioned forecast.",
            exposure="Metadata and reference descriptions exposed. Figure not digitized yet. "
            "Prior Ki67 and POLR2A favor high apparent speeds. This is a different lab.",
            times_sha256=digest(folder / "times.csv"),
            prediction_sha256=digest(folder / "prediction.csv.gz"),
        ),
    )


if __name__ == "__main__":
    forecast()
