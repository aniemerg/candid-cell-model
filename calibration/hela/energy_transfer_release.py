"""Grade previously fixed HeLa FRET traces; infer neither ATP nor temperature from ratio alone."""

import json
import numpy as np

from .energy_transfer import KINDS, LOCK, OPTICS
from .measures import DATA, OUT, digest, first_cross, native, read, write, write_json


def rauter(switch=5.0):
    rows = read(DATA / "energy_transfer/rauter_fig2_ae.csv")
    for comp, label in zip(KINDS, ("cytosol", "mitochondria"), strict=True):
        use = [r for r in rows if r["compartment"] == label and float(r["time_min_approx"]) < 65]
        time = np.array([float(r["time_min_approx"]) for r in use]) - switch
        value = np.array([float(r["mean_fret_cfp_ratio"]) for r in use])
        sd = np.array([float(r["sd_ratio_approx"]) for r in use])
        ref = np.mean(value[time < 0])
        yield comp, time[time > 0] * 60, value[time > 0] / ref, sd[time > 0] / ref


def one_score(model, comp, optics, t, phat, target, sd):
    # Half of the *observed* last-marker change, for both curves.
    half = (1.0 + target[-1]) / 2.0

    def falling(y):
        h = first_cross(np.r_[0.0, t] / 60.0, 1.0 - np.r_[1.0, y], 1.0 - half)
        return h["crossing_h"]  # here time was supplied in minutes

    return dict(
        model=model,
        compartment=comp,
        optics=optics,
        **native(phat, target),
        within_sd=int((abs(phat - target) <= sd).sum()),
        last_time_min=t[-1] / 60.0,
        last_observed=target[-1],
        last_predicted=phat[-1],
        max_sample_observed=max(target),
        max_sample_predicted=max(phat),
        half_fall_target=half,
        observed_min=falling(target),
        predicted_min=falling(phat),
    )


def release(output=OUT):
    settings = json.loads((LOCK / "settings.json").read_text())
    if settings["prediction_sha256"] != digest(LOCK / "prediction.csv.gz"):
        raise ValueError("Changed forecast")
    pred = read(LOCK / "prediction.csv.gz")
    scores, points = [], []
    for comp, t, y, sd in rauter():
        for name in dict.fromkeys(r["model"] for r in pred):
            use = [r for r in pred if r["model"] == name and r["compartment"] == comp]
            tx = np.array([float(r["seconds"]) for r in use])
            for optic in OPTICS:
                response = np.array([float(r[optic]) for r in use])
                x = np.interp(t, tx, response)
                scores.append(one_score(name, comp, optic, t, x, y, sd))
                for index, z in enumerate(t):
                    points.append(
                        dict(
                            model=name,
                            compartment=comp,
                            optics=optic,
                            seconds=z,
                            prediction=x[index],
                            observed=y[index],
                            relative_sd=sd[index],
                            error=x[index] - y[index],
                        )
                    )
        scores.append(one_score("flat", comp, "none", t, np.ones_like(y), y, sd))
    summary = []
    for m, k in dict.fromkeys((r["model"], r["optics"]) for r in scores):
        group = [r for r in scores if r["model"] == m and r["optics"] == k]
        summary.append(
            dict(
                model=m,
                optics=k,
                mean_compartment_mae=np.mean([r["mae"] for r in group]),
                bias=np.mean([r["bias"] for r in group]),
                within_sd=sum(r["within_sd"] for r in group),
                n=sum(r["n"] for r in group),
            )
        )
    folder = output / "energy_transfer"
    for key, v in (("scores", scores), ("matched", points), ("summary", summary)):
        write(folder / (key + ".csv"), v)
    write_json(
        folder / "readout.json",
        dict(
            source=digest(DATA / "energy_transfer/rauter_fig2_ae.csv"),
            scale="One baseline marker at 0.9 min for each compartment. First medium switch "
            "at 5 min. Score the six subsequent marked means before 65 min. The time "
            "series share a denominator. Normalized SD ignores baseline uncertainty.",
            limitations="First post-switch points 3.1 and 4.8 min. A sub-minute rise is "
            "unresolved. Report sampled maxima and full model peaks separately. "
            "Timing to half the observed final decrease uses linear interpolation "
            "between sampled markers, with the baseline carried to zero. No "
            "crossing is left blank. Later 2-DG exposure is excluded.",
            units="FRET/CFP divided by the first mean. Cell SD ≠ uncertainty of three experiments.",
        ),
    )
    for r in scores:
        if r["model"] in ("nominal", "flat") and r["optics"] in ("heated", "ambient", "none"):
            print(
                r["model"],
                r["optics"],
                r["compartment"],
                round(r["mae"], 4),
                r["observed_min"],
                r["predicted_min"],
            )


if __name__ == "__main__":
    release()
