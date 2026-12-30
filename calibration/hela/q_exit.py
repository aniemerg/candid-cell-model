"""Where must free queuine go to explain the missing medium q signal?

Keep total cytosolic first-order clearance fixed. The experimental variable
is the fraction not returned to the medium. Both compounds, early/late
sampling and the knockout use the identical hypothesis. The loss reservoir
is unobserved and does not license a biological interpretation. Explicitly
measure the cost in material of explaining the concentration contrasts.
"""

import sys
from pathlib import Path
from statistics import mean
from . import q_surface as pulse, q_recovery as late
from .measures import OUT, write, write_json

DEST = OUT / "q_exit"
SHARES = (0.0, 0.25, 0.5, 0.75, 1.0)
SPEEDS = ("constant", "fast")


def trial(tag, share, rtol=2e-7, *, knockout=None):
    label = f"{tag}_{int(share * 100)}"
    z, p, t = pulse.trial(tag, rtol=rtol, exit_fraction=share)
    if knockout is None:
        knockout = {}
        for form, doses in late.DOSES.items():
            for d in doses:
                ko = pulse.projected(
                    tag, form, d, late.BASE, rtol=rtol, genotype=late.KO, exit_fraction=share
                )
                knockout[form, d] = ko[-1]
    wild = {
        (r["form"], r["dose_nM"]): r for r in z if r["study"] == "burtnyak" and r["time_h"] == 48
    }
    _, contrasts = late.protocols(label, wild=wild, knockout=knockout)
    for r in z + p + t:
        r["scenario"] = label
    z += [dict(r, scenario=label) for r in knockout.values()]
    for r in contrasts:
        a, b = (wild[r["form"], r["dose_nM"]], knockout[r["form"], r["dose_nM"]])
        for name, v in (("wt", a), ("ko", b)):
            r[name + "_missing_pmol"] = v["unrecovered_q_pmol"]
            r[name + "_missing_fraction"] = v["unrecovered_q_pmol"] / r["nominal_pmol"]
    return z, p, t, contrasts, knockout


def overview(profiles, points, ratio):
    scores = pulse.summary(points)
    pairs = late.stats(ratio)

    def mae(k, f="q"):
        return next(r["mae"] for r in scores if r["endpoint"] == k and r["form"] == f)

    def contrast(k, f):
        return next(r["mae"] for r in pairs if r["endpoint"] == k and r["form"] == f)

    q = [r for r in ratio if r["form"] == "q"]
    low = next(r for r in q if r["dose_nM"] == 25)
    return dict(
        scenario=profiles[0]["scenario"],
        share=profiles[0]["exit_fraction"],
        pulse=mae("pulse"),
        asn=mae("asn"),
        gel_q=mae("gel"),
        gel_Q=mae("gel", "Q"),
        media_ratio_q=contrast("ratio", "q"),
        media_ratio_Q=contrast("ratio", "Q"),
        cytosol_delta_q=contrast("cytosol", "q"),
        cytosol_delta_Q=contrast("cytosol", "Q"),
        medium_q=mae("medium"),
        medium_Q=mae("medium", "Q"),
        cytosol_q=mae("cytosol"),
        cytosol_Q=mae("cytosol", "Q"),
        ratio_q_25=low["predicted_ratio"],
        ratio_q_25_obs=low["observed_ratio"],
        high_ratio_mae=mean(abs(r["error_ratio"]) for r in q if r["dose_nM"] > 25),
        q_25_missing_fraction=low["wt_missing_fraction"],
        q_25_ko_missing_fraction=low["ko_missing_fraction"],
        q_25_wt_cyt_difference_pmol=low["predicted_cyt_difference_pmol"],
        q_25_obs_cyt_difference_pmol=low["observed_cyt_difference_pmol"],
        balance_pmol=max(abs(r["q_error_pmol"]) for r in profiles),
        min_physical=min(r["min_physical"] for r in profiles),
    )


def experiment(dest=DEST):
    profiles, points, timing, contrasts, summary = [], [], [], [], []
    for share in SHARES:
        ko = None
        for tag in SPEEDS:
            z, p, t, c, ko = trial(tag, share, knockout=ko)
            profiles += z
            points += p
            timing += t
            contrasts += c
            m = overview(z, p, c)
            summary.append(m)
            print(
                m["scenario"],
                *(
                    f"{k}={m[k]:.4g}"
                    for k in (
                        "pulse",
                        "gel_q",
                        "ratio_q_25",
                        "high_ratio_mae",
                        "q_25_missing_fraction",
                        "cytosol_q",
                        "balance_pmol",
                    )
                ),
                flush=True,
            )
        write(dest / "overview.csv", summary)
        write(dest / "profiles.csv.gz", profiles)
        write(dest / "points.csv", points)
        write(dest / "timing.csv", timing)
        write(dest / "contrasts.csv", contrasts)
        write(dest / "metrics.csv", pulse.summary(points))
        write(dest / "genotype.csv", late.stats(contrasts))
    write_json(
        dest / "basis.json",
        dict(
            references=[
                "https://doi.org/10.1073/pnas.2425364122",
                "https://doi.org/10.1261/rna.075556.120",
            ],
            stage="Development only. The 25 nM WT/KO discrepancy motivated this experiment. Outcomes already known.",
            method="Retain 0.9/h total free-base clearance and assign 0, 25, 50, 75 or 100% to a cumulative unobserved pool instead of re-export. "
            "Cross with 1 or 1.75 times transport per surface chain. No extra internalization. Use the same parameters for both exposures and genotypes. "
            "SLC35F2 knockout retains the residual route, so only the exit share can change that genotype. Its final state is reused for the other speed.",
            units="Mean absolute errors in fractions for gels and pulses, pmol/well for medium and cytosol, dimensionless for ratios. "
            "The q or Q suffix of pooled gel and amount scores identifies the starting molecule, including observed products. "
            "WT/KO and WT minus KO contrast only that molecule. The 25 nM q ratio and cytosol contrast are values, not errors. "
            "The high-dose ratio error uses 100 and 250 nM q. Missing fraction is unobserved material over initial input. "
            "The separate missing pool is counted in the well balance.",
            limits="The measurements cannot identify chemical conversion, sequestration or recovery loss. A fixed extraction multiplier would not change available medium substrate. "
            "A fitted sink in this exercise changes the dynamics and would require direct evidence for its destination.",
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
