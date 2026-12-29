"""Compare YRDC demand and eEF1A delivery with equal TARS1 supply.
Add both transfer extents for threonine use and AMP/PPi formation.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l05_tars1 as t
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ThrParalog(t.ThrCharging):
    source = (
        "A2RTX5 RHEA:24624. Human TARS3 function inferred by similarity. "
        "Conditional on cytosolic active protein. Borrow TARS1 1/(U^3 T) "
        "net charging and its competent tRNA cohort. No editing inferred."
    )


class ThrAcceptorAccess(Component):
    source = "Assume 2/T tRNA access shared with TARS1."
    available: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)


active = cell.stock(cytosol, "active_tars3", U)
parts: tuple[Component, ...] = (
    ThrAcceptorAccess(available=t.free),
    ThrParalog(ligase=active, free=t.thr, empty=t.free, charged=t.charged,
               atp=t.atp_c, released=t.amp, phosphate=t.ppi),
    synthesis(active, 0 * U / T, source="Conditional supply only, expression unresolved."),
    degradation(active, 0.05 / T, source="Borrow TARS1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
