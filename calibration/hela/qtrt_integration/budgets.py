"""Four-substrate lower bounds for the same TGT in the Zhang pulses.

See requirements.md. No fitting or modification of active amounts.
The paired-chain ceiling uses the modeled total stocks at each time.
"""

import numpy as np
from scipy.integrate import trapezoid
from scipy.optimize import brentq

from runs.hela.queuine import SPECIES
from .. import qdata
from ..measures import write
from .evidence import zhang_cell
from .simulations import DIRECT, FOLD, RNA, BOTH, sample_grid
from .summarize import project, series

READING = 0.0005  # Absolute geometric extraction allowance in Zhang S2B/D.


def minimum(start, end, pools, kr_over_w, allowance=0.0, loss=0.0):
    """A conservative lower bound on ∫ kcat E dt in U.

    Each v_i = w_i G_i z, with G_i no larger than all the unmodified
    stock P_i(1-x_i). Each increase needs new exchanges. The common free
    turnover term kr ∫z is paid once, using its strongest lower bound.
    A cumulative loss L can only raise both bounds because x(t) >=
    x(0)*exp(-L(t)). The zero-loss version needs no growth trajectory.
    """
    left = np.minimum(start + allowance, 1)
    right = np.maximum(end - allowance, 0)
    # The minimal permitted end under loss without any further exchange.
    floor = left * np.exp(-loss)
    gains = np.maximum(0, right - floor) * pools
    adjustment = (np.log1p(-np.minimum(floor, right)) - np.log1p(-right)) * kr_over_w
    return gains, adjustment


def budget(start, end, pools, kr_over_w, available, loss):
    def required(allowance=0, retirement=0):
        gain, other = minimum(start, end, pools, kr_over_w, allowance, retirement)
        return gain.sum() + max(other)

    gains, other = minimum(start, end, pools, kr_over_w)
    total = required()
    # Smallest symmetric freedom of all endpoint readings that would
    # merely remove this necessary-condition violation, with no loss.
    tolerance = 0.0
    if total > available:
        tolerance = brentq(lambda e: required(e) - available, 0.0, 0.5)
    return dict(
        **{"gain_" + g + "_u": v for g, v in zip(SPECIES, gains, strict=True)},
        exchange_floor_u=gains.sum(),
        strongest_term=SPECIES[int(np.argmax(other))] if max(other) > 0 else "",
        shared_term_u=max(other),
        required_u=total,
        favorable_u=required(READING),
        required_with_renewal_u=required(retirement=loss),
        favorable_with_renewal_u=required(READING, loss),
        min_common_reading_allowance=tolerance,
    )


def budgets(out, rtol, refinement):
    results, pools_table = [], []
    for v in (DIRECT, FOLD, RNA, BOTH):
        for j, dose in enumerate(qdata.DOSES):
            cell = zhang_cell(dose, v)
            p = cell.profile.pulse
            if p.law != "product" or any(w <= 0 for w in p.weights):
                raise ValueError("Need the product law and positive weights")
            K = p.kr / np.array(p.weights)
            rows = project(cell.integrate(sample_grid(16, refinement), rtol=rtol))
            obs = qdata.assays().measured[j, :4].T
            for i, (a, b) in enumerate(zip(qdata.TIMES[:-1], qdata.TIMES[1:], strict=True)):
                segment = [r for r in rows if a <= r["dose_h"] <= b]

                def field(key):
                    return series(segment, key)

                def integral(values):
                    return trapezoid(values, field("dose_h"))

                active = p.kcat_h * field("catalytic_tgt_u")
                saturation = field("q_uM") / (p.kq + field("q_uM"))
                paired = (
                    np.minimum(
                        field("QTRT1_total_u") - field("immature_qtrt1_u"), field("QTRT2_total_u")
                    )
                    * cell.context.accessible_tgt
                )
                supply = integral(active)
                limit = integral(p.kcat_h * paired)
                loss = integral(field("growth_h") + cell.config.kinetics.trna_loss_h)
                start, end = obs[i : i + 2]
                stats = budget(start, end, p.pools, K, limit, loss)
                modeled = np.array(
                    [[r["fraction_" + g] for g in SPECIES] for r in (segment[0], segment[-1])]
                )
                mg, mo = minimum(*modeled, p.pools, K, loss=loss)
                minimum_model = mg.sum() + max(mo)
                saturated = integral(active * saturation)
                results.append(
                    dict(
                        variant=v.name,
                        dose_nM=dose,
                        start_h=a,
                        end_h=b,
                        **stats,
                        renewal_integral=loss,
                        modeled_exchange_u=integral(field("exchange_u_h")),
                        modeled_required_u=minimum_model,
                        modeled_capacity_with_free_q_u=saturated,
                        modeled_slack_u=saturated - minimum_model,
                        active_capacity_u=supply,
                        all_eligible_capacity_u=limit,
                        shortfall_u=stats["required_u"] - supply,
                        all_eligible_shortfall_u=stats["required_u"] - limit,
                        all_eligible_favorable_shortfall_u=stats["favorable_u"] - limit,
                        all_eligible_favorable_with_renewal_shortfall_u=stats[
                            "favorable_with_renewal_u"
                        ]
                        - limit,
                    )
                )
                if v == DIRECT:
                    # Alternative HeLa tRNA quantities already in qdata.py.
                    # Vary only the arithmetic floor with these pool estimates.
                    # No simulation or expression input changes.
                    for tag, pools in dict(
                        shared=p.pools, **qdata.pool_scenarios(cell.context)
                    ).items():
                        y = budget(start, end, pools, K, limit, loss)
                        pools_table.append(
                            dict(
                                dose_nM=dose,
                                start_h=a,
                                end_h=b,
                                scenario=tag,
                                **{
                                    "pool_" + g + "_u": w
                                    for g, w in zip(SPECIES, pools, strict=True)
                                },
                                **y,
                                active_capacity_u=supply,
                                all_eligible_capacity_u=limit,
                                all_eligible_favorable_shortfall_u=y["favorable_u"] - limit,
                            )
                        )
        print("capacity", v.name, flush=True)
    write(out / "joint_capacity.csv", results)
    write(out / "pool_sensitivity.csv", pools_table)
