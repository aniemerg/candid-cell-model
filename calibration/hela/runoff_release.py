"""Source-reported speed and its consequences for the protein budget."""

import json
import math

from .runoff import LOCK
from .measures import DATA, OUT, digest, read, write, write_json


def score(output=OUT):
    target = read(DATA / "runoff/reported.csv")
    if len(target) != 1 or target[0]["unit"] != "amino_acids_per_second":
        raise ValueError("Need one reported reporter-speed estimate")
    v = float(target[0]["value"])
    settings = json.loads((LOCK / "settings.json").read_text())
    if digest(LOCK / "times.csv") != settings["times_sha256"]:
        raise ValueError("Changed forecast")
    timing = [
        r
        for r in read(LOCK / "times.csv")
        if r["geometry"] == "nominal" and r["construct"] == "ODC"
    ]
    bound = read(OUT / "polysomes/capacity.csv")[0]
    rib = float(bound["competent"])
    occupied = float(bound["upper_engaged"])
    demand = float(bound["requested_cytosolic_aa_s"])
    k = float(bound["required_replacement_aa_s"])
    growth = float(bound["required_growth_aa_s"])
    scores = []
    for r in timing:
        u = float(r["speed_aa_s"])
        available = (rib * u - k) / growth
        with_poly = (occupied * u - k) / growth
        scores.append(
            dict(
                model=r["rate"],
                speed_aa_s=u,
                reported_aa_s=v,
                speed_error=u - v,
                abs_error=abs(u - v),
                slope_error_s_aa=1.0 / u - 1.0 / v,
                engaged_ribosomes_needed=demand / u,
                ribosomes_available=rib,
                ribosomes_needed_over_available=demand / (u * rib),
                max_capacity_fraction_of_request=rib * u / demand,
                min_doubling_all_engaged_h=24.67 / available if available > 0.0 else None,
                min_doubling_at_polysome_bound_h=24.67 / with_poly if with_poly > 0.0 else None,
            )
        )
    budgets = []
    for high in [r["speed_aa_s"] for r in scores if r["speed_aa_s"] > v]:
        for label, n in (
            ("no_idle", rib),
            ("one_monosome_per_message", occupied),
            ("polysome_fit", demand / settings["rates"]["polysome_speed"]),
        ):
            top = min(1.0, (n / demand - 1.0 / high) / (1.0 / v - 1.0 / high))
            budgets.append(
                dict(
                    fast_speed=high,
                    slow_speed=v,
                    occupancy=label,
                    available=n,
                    mean_minimum=demand / n,
                    max_slow_share_of_made_residues=top if top >= 0.0 else None,
                    feasible_fast_only=int(top >= 0.0),
                )
            )
    folder = output / "runoff"
    write(folder / "velocity.csv", scores)
    write(folder / "mixture.csv", budgets)
    write_json(
        folder / "limits.json",
        dict(
            source=settings["study"],
            primary=settings["primary"],
            comparison=settings["comparison"],
            available="One author-reported rounded velocity. The late slope over lengths was locked "
            "as dT/dL = 1/v. No time-series or individual Ttrans data were recovered. "
            "Do not infer a sampling uncertainty or count derived slopes as extra points.",
            constraint="Uniform velocity applied to the entire proteome as a counterfactual. "
            "Required residues per second include replacement and balanced net growth. "
            "At speed v occupied particles = residues/s divided by v. Upper growth "
            "bounds preserve replacement and use the reference protein composition. "
            "An optimistic monosome ceiling allows one on every mRNA plus polysomal particles.",
            mixture="For slow residue share f, total occupancy = demand × (f/vslow + (1-f)/vfast). "
            "The 4 aa/s reporter alone cannot assign f. The two reporters and polysome "
            "fraction were measured in separate HeLa cultures.",
        ),
    )
    for r in scores:
        print(r["model"], round(r["abs_error"], 3), round(r["ribosomes_needed_over_available"], 3))


if __name__ == "__main__":
    score()
