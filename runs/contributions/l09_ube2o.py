"""Monoubiquitination partitions SMAD6 away from active ALK2.

Q9C0C9. PMC3616286 reports UBE2O-dependent SMAD6 modification
and impaired type I receptor binding in the BMP7 context. Transfer
this mechanism to the existing BMP9-activated ALK2 cohort. Assume
complete exclusion by a single mark and protection when bound.
Compare phospho-SMAD1 at equal SMAD6 and receptor input. Bound
retains one phosphorylated ALK2, marked retains one ubiquitin.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_acvr2a import activated
from runs.contributions.l09_per2 import E2Exchange
from runs.contributions.l09_uba1 import enzyme, loaded
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Smad6Choice(Component):
    source = (
        "Assume 1 T encounter at unit ALK2 with 2 T residence. "
        "Use the same unit encounter scale for transfer from the "
        "hybrid E2/E3 thioester. Omit reversal in the short pulse."
    )
    receptor: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    writing = parameter(1 / (U * T), nonnegative=True)
    inhibit = cycle(rate=capture * receptor * inhibitor,
                    per_cycle=[spend(1, receptor), spend(1, inhibitor), form(1, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, receptor), form(1, inhibitor)])
    mark = cycle(rate=writing * charged * inhibitor,
                 per_cycle=[move(1, charged, free), move(1, inhibitor, marked)], publish_extent=True)


free = cell.stock(cytosol, "free_ube2o", U)
charged = cell.stock(cytosol, "ube2o_ub", U)
smad6 = cell.stock(cytosol, "available_smad6", U)
bound = cell.stock(cytosol, "smad6_bound_active_alk2", U)
marked = cell.stock(cytosol, "monoubiquitinated_smad6", U)
charge = E2Exchange(donor=loaded, acceptor=free, released=enzyme, loaded=charged).named("charge_ube2o")
route = Smad6Choice(receptor=activated, inhibitor=smad6, bound=bound, charged=charged,
                    free=free, marked=marked)
parts: tuple[Component, ...] = (
    charge, route, Access(pool=smad6).named("smad6_access"),
    Access(pool=free).named("free_ube2o_access"),
    synthesis(free, 0 * U / T, source="Optional pulse as for UBE2L3."),
    degradation(free, 0.1 / T, source="Borrow 10 T idle E2 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, charged, smad6, bound, marked)}
