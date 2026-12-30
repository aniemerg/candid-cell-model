"""Condition on one observed 24 h occupancy per aging and oxygen state.

Langgut & Reisser doi:10.1093/nar/23.13.2488. The marked deficit under
7% oxygen after delaying q has two observables. Fit only the bulk tRNA
fraction by changing effective TGT activity with all existing molecular
stocks conserved. Compare with loss of SLC35F2 activity at fixed TGT.
A fitted multiplier is conditional on transport, accessible substrate,
age, assay weight and turnover. It cannot identify a particular kinase.
"""

from pathlib import Path
import sys
from scipy.optimize import brentq

from .langgut_conditions import prepare, dose
from .langgut_release import observed
from .measures import OUT, write, write_json

DEST = OUT / "q_activity"


def calibrate(pre, arm, oxygen, rows):
    target = next(
        r
        for r in observed()
        if r["arm"] == arm and r["time_h"] == 24.0 and r["panel"] == "B" and r["oxygen"] == oxygen
    )
    y = target["observed"]

    def fraction(multiplier):
        r = dose(pre, arm, "mapping", oxygen, tgt=multiplier, samples=(24.0,))[-1]
        rows.append(
            dict(
                oxygen=oxygen,
                arm=arm,
                active=multiplier,
                observed=y,
                predicted=r["Q_fraction"],
                free_q_nM=r["q_whole_nM"],
            )
        )
        return r["Q_fraction"] - y

    active = brentq(fraction, 0.0, 1.0, xtol=1.0e-5, rtol=5.0e-5)
    return active


def fit(dest=DEST):
    rows, curve, params = [], [], []
    for o in (7, 21):
        start = prepare("late", o)
        for arm in ("b", "a"):
            pre = start[arm]
            activity = calibrate(pre, arm, o, curve)
            params.append(dict(oxygen=o, arm=arm, active_fraction=activity))
            print(o, arm, activity, flush=True)
            for name, tgt, carrier in (
                ("intact", 1.0, 1.0),
                ("carrier_off", 1.0, 0.0),
                ("low_activity", activity, 1.0),
                ("inactive", 0.0, 1.0),
            ):
                rows += dose(pre, arm, name, o, tgt=tgt, carrier=carrier)
    write(dest / "parameters.csv", params)
    write(dest / "traces.csv", rows)
    write(dest / "response.csv", curve)
    write_json(
        dest / "calibration.json",
        dict(
            source="https://doi.org/10.1093/nar/23.13.2488",
            fit="Four conditional activity multipliers, one per 24 h occupancy, no confidence intervals. "
            "Use the day-2 medium exchange and dose in a, day-4 dose in b. Keep the late transport preparation fixed. "
            "Changing the fraction of catalytically available QTRT1 scales only the activity of assembled QTRT1:QTRT2. "
            "No synthesis, degradation or independent tRNA production is added.",
            alternatives="Intact TGT and intact carrier. Intact TGT and complete loss of SLC35F2 activity while residual uptake remains. "
            "Completely inactive TGT. Fitting the fraction means these 24 h occupancies have no predictive weight.",
            limitations="The 1% point in b at 7% has a ±2 percentage point reading range. Zero activity could be sufficient. "
            "This is effective activity during the post-dose observation, not evidence for a molecular regulatory step. "
            "Turning off all entry in a q-free culture would leave both readouts at zero, which conflicts with Fig. 1A.",
        ),
    )


if __name__ == "__main__":
    fit(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
