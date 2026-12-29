"""Product-dependent partition of the existing ADP-selective RNR pool.

P23921 GO:0004748 (IEA). l05_txnrd1 already owns RNR supply, free
enzyme loss, thioredoxin use and ADP reduction. Human RR1 structures
and oligomerization, doi:10.1038/nsmb.2007, support inactive hexamers
in the presence of dATP. Track inhibited activity equivalents without
prescribing oligomer stoichiometry. Model dATP as a buffered signal
relative to enzyme binding, counting total rather than free nucleotide.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l02_glycan import kinase
from runs.contributions.l05_txnrd1 import rnr, dadp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RnrFeedback(Component):
    source = (
        "Assume net dADP phosphorylation by the same cytosolic NDP kinase "
        "capacity as l02_glycan (EC 2.7.4.6) at its low-load rate. "
        "Assume equal switching rates at 1 U dATP. ATP activation and "
        "substrate specificity factors otherwise implicit. Retirement "
        "applies to available complexes, protected while inactive."
    )
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    ndpk: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    triphosphate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * U * T), nonnegative=True)
    inhibition = parameter(1 / (U * T), nonnegative=True)
    recovery = parameter(1 / T, nonnegative=True)
    ceiling = parameter(4 * U / T, nonnegative=True)
    access = share(active, capacity=ceiling, grant=proportional)
    phosphorylate = cycle(
        rate=efficiency * ndpk * donor * diphosphate,
        per_cycle=[spend(1, diphosphate), spend(1, donor), form(1, triphosphate), form(1, spent)],
        publish_extent=True,
    )
    suppress = flow(source=active, target=inactive, rate=inhibition * active * triphosphate)
    restore = flow(source=inactive, target=active, rate=recovery * inactive)


datp = cell.stock(cytosol, "datp", U)
inactive = cell.stock(cytosol, "inhibited_adp_selective_rnr", U)
feedback = RnrFeedback(active=rnr, inactive=inactive, ndpk=kinase, diphosphate=dadp,
                       triphosphate=datp, donor=atp_c, spent=adp_c)
parts: tuple[Component, ...] = (feedback,)
# No prior products or inhibited activity in the tracked reduction pulse.
start: dict[Stock, Quantity] = {datp: 0 * U, inactive: 0 * U}
