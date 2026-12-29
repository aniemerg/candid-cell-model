"""Optional thyroid epithelial receptor pulse. Keep surface, retained
and internal receptor totals fixed. Count one lateral SCRIB per retained
TSHR, unavailable for PAR support in this limiting competition case.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_arap2 import active
from runs.contributions.l08_scrib import lateral
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ThyrotropinTraffic(Component):
    source = (
        "PMID 15775968 HEK293 and FRTL-5 thyroid cells. SCRIB binds "
        "TSHR, opposes basal uptake and promotes recycling via betaPIX, "
        "GIT1 and ARF6. Assume permissive betaPIX and GIT1, reading "
        "available ARF6-GTP as a traffic signal. Bound receptors must "
        "release before basal uptake. Pool delivery and SCRIB capture. "
        "Borrow l08_scrib docking and departure hazards at unit inputs "
        "and match uptake to departure. No TSH stimulation inferred."
    )
    receptor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(0.5 / T, nonnegative=True)
    return_rate = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=capture * scaffold * receptor,
                 per_cycle=[move(1, receptor, retained), spend(1, scaffold)])
    release = cycle(rate=off * retained, per_cycle=[move(1, retained, receptor), form(1, scaffold)])
    enter = flow(source=receptor, target=internal, rate=uptake * receptor)
    recycle = cycle(rate=return_rate * internal * scaffold * signal,
                    per_cycle=[move(1, internal, retained), spend(1, scaffold)], publish_extent=True)


surface, retained, internal = (
    cell.stock(cytosol, name, U) for name in ("surface_tshr", "tshr_scrib", "internal_tshr")
)
parts: tuple[Component, ...] = (
    Access(pool=lateral).named("lateral_scrib_access"),
    Access(pool=surface).named("surface_tshr_access"),
    ThyrotropinTraffic(receptor=surface, scaffold=lateral, retained=retained, internal=internal, signal=active),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, retained, internal)}
