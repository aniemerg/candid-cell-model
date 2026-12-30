"""Do the q pulse and Q salvage adjustments still help in 48-hour wells?

Keep one parameter set for each candidate across both forms and all doses.
Early vs late trade-offs and genotype contrasts are explicit. No loss to
the unobserved reservoir. Prior outcomes were known before this comparison.
"""

from pathlib import Path
import sys
from . import q_exit, q_recovery, q_surface
from .measures import OUT, write, write_json

DEST = OUT / "q_specific"
CHOICES = ("constant", "base_fast", "hung", "specific")


def experiment(dest=DEST):
    z, p, t, c, s = [], [], [], [], []
    for name in CHOICES:
        # The KO differs between conversion settings. Simulate anew.
        a, b, d, e, _ = q_exit.trial(name, 0.0)
        for r in a + b + d + e:
            r["scenario"] = name
        m = q_exit.overview(a, b, e)
        z += a
        p += b
        t += d
        c += e
        s.append(m)
        print(
            name,
            *(
                f"{k}={m[k]:.5g}"
                for k in ("pulse", "asn", "gel_q", "gel_Q", "medium_Q", "cytosol_q", "balance_pmol")
            ),
            flush=True,
        )
    write(dest / "overview.csv", s)
    write(dest / "profiles.csv.gz", z)
    write(dest / "points.csv", p)
    write(dest / "timing.csv", t)
    write(dest / "contrasts.csv", c)
    write(dest / "metrics.csv", q_surface.summary(p))
    write(dest / "genotype.csv", q_recovery.stats(c))
    write_json(
        dest / "basis.json",
        dict(
            studies=[
                "https://doi.org/10.1261/rna.075556.120",
                "https://doi.org/10.1073/pnas.2425364122",
                "https://doi.org/10.1093/nar/gkac1231",
            ],
            design="Cross two factors on the shared cell. Raise SLC35F2 q capacity by 75% without changing Q capacity or the separate q route. "
            "Transfer the earlier QNG1-deficient fit for Q phosphorylation and the corresponding q/Q return rates. "
            "Constant is neither, base_fast only the former, hung only the latter, specific both. See q_salvage for the matched 24 h comparison.",
            scope="Development only. Examine failures across the early two-dose trajectories, 48 h gels, medium, cytosol, genotype contrasts and 24 h knockout. "
            "Keep all denominators. Exclude missing peaks. Use no summed score and no hidden removal. Counts use the assumed pulse inoculum and fitted common late-well inoculum.",
            units="See q_exit/basis.json. Ratios are dimensionless. Fractions are 0 to 1. The absolute well amounts are pmol.",
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
