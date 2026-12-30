"""WT vs SLC35F2 KO at matched dose, form and sampling time.

Burtnyak et al. doi:10.1073/pnas.2425364122, Fig S9B/C and S10B/C.
A WT/KO ratio cancels a single common recovery multiplier for the same
analyte and dose. It cannot cancel differences in cell number, genotype
effects on recovery or misassigned peaks. The knockout enters explicitly,
including residual q entry and uptake into tRNA. KO is not a blank for q.
"""

from pathlib import Path
import sys

from runs.hela.preparations import PREPARATIONS
from .q_surface import projected, parsed
from .measures import OUT, native, read, write, write_json

DEST = OUT / "q_recovery"
BASE = PREPARATIONS["common"].initial_cells
DOSES = {"q": (25, 100, 250), "Q": (5, 10, 25, 100, 250)}
WT = "WT"
KO = "SLC35F2_KO"


def targets():
    return {
        (r["form"], r["dose_nM"], r["genotype"], r["readout"]): r["observed"]
        for r in parsed()
        if r["category"] in ("medium", "cytosol")
    }


def matched(tag, table, *, n=BASE):
    obs = targets()
    pairs = []
    for form, doses in DOSES.items():
        bath = "medium_" + form + "_pmol"
        cyt = "cytosol_" + form + "_pmol"
        for d in doses:
            a, b = (table[form, d, k] for k in (WT, KO))
            y, z = (obs[form, d, k, bath] for k in (WT, KO))
            medium_a, medium_b = float(a[bath]), float(b[bath])
            recovery = z / medium_b
            joint = all((form, d, g, cyt) in obs for g in (WT, KO))

            def diff():
                return obs[form, d, WT, cyt] - obs[form, d, KO, cyt]

            pairs.append(
                dict(
                    scenario=tag,
                    cells0=n,
                    form=form,
                    dose_nM=d,
                    nominal_pmol=d * 2.0,
                    wt_observed_pmol=y,
                    ko_observed_pmol=z,
                    wt_predicted_pmol=medium_a,
                    ko_predicted_pmol=medium_b,
                    observed_ratio=y / z,
                    predicted_ratio=medium_a / medium_b,
                    error_ratio=medium_a / medium_b - y / z,
                    apparent_recovery=recovery,
                    rescaled_wt_pmol=recovery * medium_a,
                    observed_cyt_difference_pmol=diff() if joint else None,
                    predicted_cyt_difference_pmol=float(a[cyt]) - float(b[cyt]) if joint else None,
                    modeled_ko_inside_pmol=float(b[cyt]),
                    observed_ko_inside_pmol=obs.get((form, d, KO, cyt)),
                    observed_bound_difference_unknown=True,
                    model_bound_difference_pmol=float(a["bound_pmol"]) - float(b["bound_pmol"]),
                )
            )
    return pairs


def protocols(tag, n=BASE, rtol=2e-7, *, wild=None, knockout=None):
    by = {}
    for genotype, cache in ((WT, wild), (KO, knockout)):
        for form, doses in DOSES.items():
            for d in doses:
                if cache is None:
                    z = projected(tag, form, d, n, rtol=rtol, genotype=genotype)[-1]
                else:
                    z = cache[form, d]
                by[form, d, genotype] = z
    return by, matched(tag, by, n=n)


def stats(rows):
    metrics = []
    for tag, n, form in dict.fromkeys((r["scenario"], r["cells0"], r["form"]) for r in rows):
        part = [r for r in rows if r["scenario"] == tag and r["cells0"] == n and r["form"] == form]
        for key, p, y in (
            ("ratio", "predicted_ratio", "observed_ratio"),
            ("raw", "wt_predicted_pmol", "wt_observed_pmol"),
            ("scaled", "rescaled_wt_pmol", "wt_observed_pmol"),
            ("cytosol", "predicted_cyt_difference_pmol", "observed_cyt_difference_pmol"),
        ):
            z = [r for r in part if r[y] is not None]
            scores = native([r[p] for r in z], [r[y] for r in z])
            metrics.append(dict(scenario=tag, initial_cells=n, form=form, endpoint=key, **scores))
    return metrics


def experiment(dest=DEST):
    rows = []
    cache = read(OUT / "q_surface/profiles.csv.gz")
    simulated = []
    for n in (BASE, 250000.0, 1.0e6):
        knockout = None
        for tag in (
            ("constant", "traffic", "weaker", "feedback", "fast", "slow", "stronger")
            if n == BASE
            else ("constant", "weaker")
        ):
            wt = (
                {
                    (r["form"], int(r["dose_nM"])): r
                    for r in cache
                    if r["scenario"] == tag
                    and r["study"] == "burtnyak"
                    and float(r["time_h"]) == 48
                }
                if n == BASE
                else None
            )
            by, z = protocols(tag, n, wild=wt, knockout=knockout)
            # All tested modifiers act through SLC35F2. When that protein
            # is absent the residual transport coefficient stays fixed.
            if knockout is None:
                knockout = {(f, d): r for (f, d, g), r in by.items() if g == KO}
                simulated += list(knockout.values())
            if wt is None:
                simulated += [r for (f, d, g), r in by.items() if g == WT]
            rows += z
            print(
                tag,
                n,
                [round(r["mae"], 4) for r in stats(z) if r["endpoint"] == "ratio"],
                flush=True,
            )
    write(dest / "profiles.csv", simulated)
    write(dest / "points.csv", rows)
    write(dest / "metrics.csv", stats(rows))
    write_json(
        dest / "meaning.json",
        dict(
            study="https://doi.org/10.1073/pnas.2425364122",
            comparison="Only LC-MS markers of the same supplied molecule in wild type and SLC35F2-deficient HeLa. "
            "No missing peak is counted as zero. For intracellular analyte use the signed WT minus KO amount. "
            "The modeled null for Q in KO disagrees with low nonzero signals. No pseudocounts.",
            assumptions="Same seeded cell count per genotype, finite 2 mL well, 48 h, shared cell parameters. Also examine a lower and higher seed. "
            "A common scale can cancel in a dose-matched medium ratio. The implied scale from each KO is diagnostic, not a correction to measured values. "
            "KO q uptake can continue through a separate route. The form-specific medium concentrations are not interchangeable.",
            scope="All these outcomes were known. The unmatched tRNA store and any other products are not constrained by the ratio. "
            "The WT calculation is reused from q_surface at the central count. KO is computed independently once per initial count.",
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
