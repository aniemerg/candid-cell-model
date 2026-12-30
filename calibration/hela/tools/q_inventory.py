"""An endpoint inventory bound independent of fitted transport and TGT speed.

Burtnyak et al. Fig S9B,C, doi:10.1073/pnas.2425364122. In pmol per well,
subtract every matched cytosolic analyte from the difference in medium q.
This isolates the requirement on *all remaining pools together*. Compare
to the maximum difference in surviving q-bearing tRNA if every WT
acceptor were modified and no knockout acceptor were modified. No use
of the APB estimates, enzyme abundance, flux constants or a steady state.
"""

from pathlib import Path
import sys

from ..measures import OUT, read, write, write_json
from ..q_recovery import BASE, DOSES, WT, KO, targets
from ..qdata import pool_scenarios
from runs.hela.context import Context, MOLECULES_PER_AMOL
from runs.hela.profile import load_profile
from runs.hela.preparations import PREPARATIONS

DEST = OUT / "q_inventory"
PER_PMOL = MOLECULES_PER_AMOL * 1e6
# Approximately 3 native pixels on a 5-decade log axis (see data/transport).
# This interval describes graphical reading only. No replicate inference.
READ = 10**0.082


def scale_options():
    c = Context()
    # Kirchner et al. doi:10.1371/journal.pbio.2000779 and Forrest et al.
    # doi:10.1371/journal.pone.0228730, using a 30 million tRNA scale from
    # doi:10.1096/fasebj.14.2.242. Neither is an absolute count of acceptors.
    groups = pool_scenarios(c)
    shared = sum(load_profile().pulse.pools) * PREPARATIONS["common"].trna_scale
    return dict(
        common=shared * c.copies_per_u,
        **{k: groups[k].sum() * c.copies_per_u for k in ("sequence", "array")},
    )


def evaluate(dest=DEST):
    obs = targets()
    # Reuse only population from the common cell simulations, preserving
    # sensitivity to how many cells were assumed to be in each WT well.
    cells = {}
    for path in ("q_surface/profiles.csv.gz", "q_recovery/profiles.csv"):
        for v in read(OUT / path):
            if (
                v["scenario"] != "constant"
                or v["form"] != "q"
                or v["genotype"] != WT
                or v["study"] != "burtnyak"
                or float(v["time_h"]) != 48
            ):
                continue
            d = int(v["dose_nM"])
            if d in DOSES["q"]:
                cells.setdefault(d, []).append(float(v["cells"]))
    scales = scale_options()
    rows = []
    for d in DOSES["q"]:
        ns = sorted(cells[d])
        if len(ns) != 3:
            raise ValueError(ns)

        def get(g, comp):
            return obs["q", d, g, comp + "_pmol"]

        wt, ko = get(WT, "medium_q"), get(KO, "medium_q")
        a, b = (get(g, "cytosol_q") + get(g, "cytosol_Q") for g in (WT, KO))
        for convention, r in (("as_plotted", 1.0), ("ko_at_input", ko / (2 * d))):
            # The sensitivity forces extracellular KO q to equal all initial
            # input. With KO consumption this would overcorrect WT and KO.
            # In that case the correction factor and the observed KO point
            # are not independent. Vary the WT/KO ratio as one quantity.
            diff = (ko - wt) / r - (a - b)
            if convention == "as_plotted":
                low = (ko + b) / READ - (wt + a) * READ
                high = (ko + b) * READ - (wt + a) / READ
            else:
                low = 2 * d * (1 - wt / ko * READ**2) - a * READ + b / READ
                high = 2 * d * (1 - wt / ko / READ**2) - a / READ + b * READ
            for tag, n0, n in zip(
                ("lower", "common", "higher"), (250000.0, BASE, 1e6), ns, strict=True
            ):
                for profile, copies in scales.items():
                    cap = n * copies / PER_PMOL
                    rows.append(
                        dict(
                            dose_nM=d,
                            convention=convention,
                            seed=tag,
                            seed_cells=n0,
                            live_wt_cells=n,
                            profile=profile,
                            acceptors_per_cell=copies,
                            medium_difference_pmol=(ko - wt) / r,
                            intracellular_difference_pmol=a - b,
                            remaining_difference_pmol=diff,
                            reading_low_pmol=low,
                            reading_high_pmol=high,
                            max_live_trna_difference_pmol=cap,
                            required_marks_per_live_cell=diff * PER_PMOL / n,
                            required_live_cells_if_only_trna=diff * PER_PMOL / copies,
                            gap_pmol=diff - cap,
                            gap_low_pmol=low - cap,
                            gap_high_pmol=high - cap,
                        )
                    )
    write(dest / "bounds.csv", rows)
    write_json(
        dest / "basis.json",
        dict(
            measurement="https://doi.org/10.1073/pnas.2425364122 S9B and C. Distinct WT and SLC35F2 knockout wells. "
            "Equal starting dose and no initial genotype imbalance in q material are assumptions.",
            calculation="D = (KO medium q − WT medium q)/r − (WT cytosolic q plus Q − KO cytosolic q plus Q), in pmol. "
            "The remaining difference includes all unmatched forms such as Q-5′MP or extracellular Q, tRNA, removed cells and any material lost or missed. "
            "The absolute cytosol amounts are used as plotted. Missing peaks are not zeros. D is not a measured loss.",
            cap="Maximum possible surviving WT minus KO tRNA marks = surviving WT cells × all four acceptors per cell / 6.02214076e11 molecules per pmol. "
            "No knockout marks are allowed in this upper envelope. Compare D with this envelope for three population and three tRNA scenarios. "
            "The constraint is on final inventory, not cumulative exchange. A positive gap requires other differences or an incorrect assumption.",
            sensitivity="First r=1. Second r = KO signal / nominal input under the extreme assumption that all KO q stays outside. "
            "A common r acts only on the extracellular q signal. Vary marked symbols by ±0.082 log10 (about 3 pixels). "
            "Reading ranges do not include extraction, cell counts, biology or platform bias. Estimated cell numbers are model outputs. "
            "Common, sequence and array sizes are scenarios, not confidence limits.",
        ),
    )
    for r in rows:
        if r["seed"] == "common" and r["dose_nM"] == 25:
            print(
                r["convention"],
                r["profile"],
                *(
                    f"{r[k]:.5g}"
                    for k in (
                        "live_wt_cells",
                        "remaining_difference_pmol",
                        "reading_low_pmol",
                        "max_live_trna_difference_pmol",
                        "gap_low_pmol",
                        "required_live_cells_if_only_trna",
                    )
                ),
            )


if __name__ == "__main__":
    evaluate(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
