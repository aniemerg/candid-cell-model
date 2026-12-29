"""Conditional postsynaptic UBE3B transfer.

Q7Z3V4. PMID 28003368 supports human HECT activity and inhibition
by calmodulin in vitro. DOI 10.1038/s41380-020-0714-8 supports
murine neuronal Ppp3cc ubiquitination. Transfer this interaction
to the postsynaptic cytosolic face. Keep gamma separate from
the beta calcineurin in l02_akap5. Compare calmodulin allocation
to beta and NFAT marking at matched repaired CaM and calcium.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_akap5 import calcium, repaired
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class UBE3BGate(Component):
    source = (
        "Assume apo CaM capture prevents loading, with 2 T basal "
        "residence and twofold faster escape at 1 U Ca. Rapid Ca "
        "sampling without retention. Borrow WWP1 unit loading "
        "scale and assume unit encounter with accessible PPP3CC. "
        "One donor for first mark. No degradation assigned."
    )
    enzyme: Stock = reads_amount(U)
    cam: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    writing = parameter(1 / (U * T), nonnegative=True)
    inhibit = cycle(rate=association * enzyme * cam,
                    per_cycle=[move(1, enzyme, bound), spend(1, cam)])
    detach = cycle(rate=escape * bound * (1 * U + calcium) / (1 * U),
                   per_cycle=[move(1, bound, enzyme), form(1, cam)])
    charge = cycle(rate=loading * enzyme * donor,
                   per_cycle=[move(1, enzyme, loaded), spend(1, donor)])
    transfer = cycle(rate=writing * loaded * target,
                     per_cycle=[move(1, loaded, enzyme), move(1, target, marked)], publish_extent=True)


active, bound, loaded, target, marked = (
    cell.stock(cytosol, name, U) for name in (
        "postsynaptic_active_ube3b", "ube3b_cam", "ube3b_ub", "available_ppp3cc", "ppp3cc_ub",
    )
)
route = UBE3BGate(enzyme=active, cam=repaired, calcium=calcium, bound=bound, donor=donor,
                  loaded=loaded, target=target, marked=marked)
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("ube3b_access"),
    synthesis(active, 0 * U / T, source="Optional postsynaptic pulse."),
    degradation(active, 0.1 / T, source="Assume free lifetime of 10 T."),
)
# Bound holds one CaM. Loaded and marked each retain one ubiquitin.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, bound, loaded, target, marked)}
