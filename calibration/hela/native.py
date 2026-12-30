"""SC03 pulse experiment, mechanism controls and numerical accuracy.

The same four substrates and fit as in accessibility, now with explicit
subunits, turnover, downstream decoding and finite nucleotide sugars.
No parameters are re-estimated against these trajectories.
"""
import argparse
import math

import numpy as np

from runs.hela import native as n
from runs.hela.context import Context
from runs.hela.profile import load_profile
from runs.hela.queuine import DONORS_UM, solve_pulse, solve_glyco
from .glyco import donor_factor, enzyme_amounts
from .measures import OUT, native, trajectory, write
from .qdata import assays, DOSES, LABELS, TIMES

q = n.q
CASES = {
    "intact": {},
    "refined": {},
    "catalysis_off": dict(activity=0.),
    "uptake_off": dict(surface=0., residual=0.),
    "carrier_off": dict(surface=0.),
    "residual_off": dict(residual=0.),
    "decoder_off": dict(decoder=False),
    "qtrt_supply_off": dict(qtrt_supply=0.),
    "glyco_off": dict(glyco=0.),
    "no_donor": dict(donors=(0., 0.)),
    "qtrt_half": dict(c=Context(accessible_tgt=.5)),
    "trna_rapid": dict(trna_loss=math.log(2)/24.),
}


def sample(trial, result, time, profile, c=Context(), supply=1.):
    """Extents, state and mass residuals are independent engine readouts."""
    def v(stock):
        return float(result.value(stock, at=float(time)*n.T).value.value)

    def init(stock):
        return float(trial.start[stock].value)

    dose_in = v(trial.entry.enter.total)
    base_loss = v(trial.base_dilution.dilute.total)
    bound = list(map(v, n.MOD))
    extent = [v(process.extent) for process in (trial.tgt.his, trial.tgt.asn, trial.tgt.aspartate,
                                                trial.tgt.tyrosine)]
    for j, sugar in enumerate(n.SUGAR):
        bound[j+2] += v(sugar)
    original = sum(map(init, (*n.MOD, *n.SUGAR)))
    checks = dict(entry=dose_in-v(q.queuine)-base_loss-v(q.guanine),
                  transfer=v(q.guanine)-sum(bound)+original-v(n.retired),
                  release=v(q.guanine)-sum(extent), ready=v(q.engaged)+v(q.ready)-init(q.engaged),
                  pooled_Q=v(q.q34)-sum(bound[:2]), pooled_G=v(q.g34)-sum(map(v,n.G[:2])))
    for j, name in enumerate(("QTRT1", "QTRT2")):
        free = (q.qtrt1, q.qtrt2)[j]
        # Closed form for the total of each chain. Independent of pairing,
        # dissociation and survival of the other partner.
        expected = (init(free)+init(q.tgt)) * (supply+(1-supply)*math.exp(-c.loss(name)*time))
        checks[name] = v(free)+v(q.tgt)-expected
    for j, gene in enumerate(("QTMAN","QTGAL")):
        checks[gene] = v(n.ACTIVE[j])-init(n.ACTIVE[j])
        checks[gene+"_spent"] = v(n.SPENT[j])-v(trial.sugars[j].attach.extent)
        checks[gene+"_donor"] = v(n.SPENT[j]) + v(n.DONOR[j])-init(n.DONOR[j])
    totals = [v(n.G[j])+bound[j]+(v(n.PROTECTED[j-2]) if j>=2 else 0.) for j in range(4)]
    for i, name in enumerate(LABELS[:4]):
        checks[name] = totals[i] - profile.pulse.pools[i]
    fractions = [b/t for b,t in zip(bound, totals, strict=True)]
    fractions.extend(v(n.MOD[j])/totals[j] for j in (2,3))
    physical = {stock.key: v(stock) for stock in trial.start}
    return dict(time_h=time, **{f"f_{name}": y for name,y in zip(LABELS,fractions,strict=True)},
                ready_u=v(q.ready), tgt_u=v(q.tgt), imported_u=dose_in, diluted_u=base_loss,
                pooled_G_u=v(q.g34), pooled_Q_u=v(q.q34), **physical,
                **{f"extent_{name}_u": x for name,x in zip(LABELS[:4],extent,strict=True)},
                minimum_u=min(physical.values()),
                max_balance_error_u=max(map(abs, checks.values())),
                **{f"balance_{name}_u": x for name,x in checks.items()})


def execute(name, dose, profile):
    options = CASES[name]
    tol = 1e-10 if name=="refined" else 1e-8
    trial = n.projection(dose, profile=profile, **options)
    result = trial.execute(until_h=float(TIMES[-1]), tolerance=tol)
    rows = [dict(dose_nm=dose, case=name, solver_tolerance=tol, status=result.status,
                 **sample(trial, result, t, profile, options.get("c", Context()),
                          options.get("qtrt_supply", 1.))) for t in TIMES]
    print(f"{name}, {dose} nM, ready(4h)={rows[6]['ready_u']:.5f} U, "
          f"largest imbalance {max(r['max_balance_error_u'] for r in rows):.2g} U", flush=True)
    return rows


def reference(profile, dose):
    """Independent adaptive solve with stationary protein and buffered donors."""
    p = profile.pulse
    y0 = profile.starts[dose]
    total = solve_pulse(p, dose, y0[:4], TIMES, method="DOP853", dense=True, rtol=5e-10)
    capacity = donor_factor(DONORS_UM)*enzyme_amounts()*profile.glyco_h
    glyco = solve_glyco(p, total, y0[4:], capacity, TIMES, method="DOP853", rtol=5e-10)
    return np.vstack([total.y[1:5]/np.asarray(p.pools)[:,None],
                      (total.y[3:5]-glyco.y)/np.asarray(p.pools[2:])[:,None]])


def experiments(output=OUT, cases=tuple(CASES)):
    profile = load_profile()
    inputs = assays()
    folder = output/"native"
    rows, scores, comparisons = [], [], []
    for i, dose in enumerate(DOSES):
        observed = inputs.measured[i]
        buffered = reference(profile, dose)
        intact = None
        for name in cases:
            points = execute(name, dose, profile)
            rows.extend(points)
            y = np.array([[r["f_"+label] for r in points] for label in LABELS])
            if name == "intact":
                intact = y
            for j, label in enumerate(LABELS):
                scores.append(dict(dose_nm=dose, case=name, tRNA=label,
                                   **trajectory(TIMES, observed[j], y[j])))
            for block, sl in (("S2", slice(0,4)), ("S3", slice(4,6))):
                diff = native(y[sl,1:], observed[sl,1:])
                comparisons.append(dict(
                    case=name, dose_nm=dose, assay=block, **diff,
                    max_change_from_intact=float(np.abs(y[sl]-intact[sl]).max()),
                    max_diff_buffered_reference=float(np.abs(y[sl]-buffered[sl]).max()),
                    worst_balance_u=max(r["max_balance_error_u"] for r in points),
                    minimum_u=min(r["minimum_u"] for r in points),
                    ready_at_4h_u=points[6]["ready_u"], tgt_at_16h_u=points[-1]["tgt_u"],
                    free_q_at_16h_u=points[-1][q.queuine.key]))
            write(folder/"traces.csv", rows)
            write(folder/"scores.csv", scores)
            write(folder/"sensitivity.csv", comparisons)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="Only the two intact pulses, scratch output")
    args = parser.parse_args()
    if args.quick:
        import tempfile
        from pathlib import Path
        with tempfile.TemporaryDirectory() as dest:
            experiments(Path(dest), ("intact",))
    else:
        experiments()
