"""Most favorable Asn modification from 3 to 4 h in the connected pulse.

Zhang S2D (doi:10.1261/rna.075556.120). The inequality is analytical
conditional on the fixed stock, affinity and exchange law. The enzyme and
chain budgets are numerical time integrals of each simulated trajectory.
"""

from dataclasses import replace
from math import log
from pathlib import Path
import sys
from scipy.integrate import trapezoid
from scipy.optimize import brentq
from runs.hela import shared
from runs.hela.cell import s, Cell, CellConfig
from .. import q_salvage
from ..measures import DATA, OUT, read, write, write_json
from ..qdata import assays, DOSES

DEST = OUT / "q_jump"


def trial(tag, points, rtol):
    rows = {
        int(r["time_h"]): r
        for r in read(DATA / "zhang/measurements.csv")
        if r["panel"] == "S2D" and r["tRNA"] == "Asn" and r["time_h"] in ("3", "4")
    }
    f, g = [float(rows[t]["fraction"]) for t in (3, 4)]
    a, b = [float(rows[t]["extraction_abs"]) for t in (3, 4)]
    base = CellConfig(
        well=s.Exposure(base_nm=10.0, initial_cells=250000.0),
        start_fractions=tuple(assays().initial[DOSES.index(10)]),
    )
    cfg = (
        replace(base, kinetics=s.Salvage(trna_loss_h=0.0))
        if tag == "finite"
        else q_salvage.apply(shared.configure(base), tag)
    )
    cell = Cell(cfg)
    p = cell.profile.pulse
    total = p.pools[1]
    k = p.kr / p.weights[1]
    if p.law != "product":
        raise ValueError("Derivation is for the independent saturation law")

    def required(y, z):
        return total * (z - y) + k * log((1 - y) / (1 - z))

    def predicted(budget):
        return brentq(lambda x: required(f, x) - budget, f, 1.0 - 1e-12)

    need = required(f, g)
    times = [3 + i / points for i in range(points + 1)]
    profile = cell.integrate(times, rtol=rtol).rows()
    active = float(trapezoid([r["tgt_u"] for r in profile], times))
    chain = float(
        trapezoid(
            [
                min(r["QTRT1_chains"], r["QTRT2_chains"]) / cell.context.copies_per_u
                for r in profile
            ],
            times,
        )
    )
    return dict(
        scenario=tag,
        intervals=points,
        rtol=rtol,
        observed_3=f,
        observed_4=g,
        model_3=profile[0]["fraction_Asn"],
        model_4=profile[-1]["fraction_Asn"],
        free_q_4_uM=profile[-1]["q_uM"],
        pool_uM=total,
        K_Asn_uM=k,
        kcat_h=p.kcat_h,
        required_capacity_uM=need,
        reading_floor_uM=required(f + a, g - b),
        required_mean_active_uM=need / p.kcat_h,
        active_capacity_uM=p.kcat_h * active,
        all_chains_capacity_uM=p.kcat_h * chain,
        minimum_speedup=need / (p.kcat_h * active),
        minimum_speedup_all_paired=need / (p.kcat_h * chain),
        max_fraction_from_observed_3=predicted(p.kcat_h * active),
        max_fraction_all_paired=predicted(p.kcat_h * chain),
    )


def experiment(dest=DEST):
    rows = []
    for name in ("finite", "shared", "traffic", "base_fast", "specific"):
        for n, tol in ((60, 2e-7), (120, 2e-8)):
            rows.append(trial(name, n, tol))
        print(
            name,
            *(
                f"{rows[-1][k]:.5g}"
                for k in (
                    "required_capacity_uM",
                    "active_capacity_uM",
                    "all_chains_capacity_uM",
                    "max_fraction_from_observed_3",
                    "max_fraction_all_paired",
                    "free_q_4_uM",
                )
            ),
            flush=True,
        )
    write(dest / "capacity.csv", rows)
    write_json(
        dest / "basis.json",
        dict(
            study="https://doi.org/10.1261/rna.075556.120 HeLa, S2D, 10 nM q. The 3 h value is an input only for this local bound. Both readings are development data.",
            bound="For unmodified Asn G, grant saturating q, no competition, no renewal, and fixed total T. Then −dG/dt ≤ kcat E(t) G/(K + G), K = kr / weight_Asn. "
            "The integral of kcat E must be at least T(f4 − f3) + K ln((1−f3)/(1−f4)). The 1 h interval makes the numerical mean enzyme equal to its integral in µM h.",
            comparison="First use simulated active TGT, then hypothetically assemble every possible heterodimer from the smaller total chain pool at each time. "
            "All other simulated enzyme budgets stay fixed. Start the optimistic trajectory at the observed 3 h Asn, not the generally lower model value. "
            "The regular model_3 and model_4 outputs come from continuous simulation from time zero. Integrate capacities by trapezoids at 60 and 30 second spacing.",
            limits="The envelope is conditional on the projected chain trajectories, exchange form, affinity and tRNA amounts. The fitted preference is not a measured binding constant. "
            "The reading floor favors the smallest change consistent with digitization alone. Biological scatter, assay bias and altered tRNA pools can change the conclusion.",
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
