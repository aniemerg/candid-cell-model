"""Compare closed-loop CP recruitment with the linear MAP1B pulse.
Looped and scanning messages each retain one eIF4G. Count initiating
and elongating ribosomes separately. Track a precursor only, without
assigning a GPI isoform or duplicating l05_cp surface enzyme supply.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l05_cap as cap, translation as tr
from runs.contributions.l05_eif4a import active
from runs.contributions.l05_exchange import ready, spent
from runs.contributions.l06_linear import LinearInitiation, accessory
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CloseLoop(cap.CapPartner):
    source = (
        "Reactome 99 R-HSA-156808 and PMID 9857202. Assume eIF4E and "
        "PABP already attached at opposite ends of one CP message. "
        "One available eIF4G bridges them reversibly with l05_cap rates. "
        "This represents noncovalent closure and leaves the template intact."
    )


class ClosedInitiation(LinearInitiation):
    source = (
        "R-HSA-156808. Recruit 43S and eIF4B/H with the same assumed "
        "unit scaling as l06_linear. eIF4A activity licenses recruitment, "
        "eIF3 and eIF1A buffered. Hold a matched 60S through scanning. "
        "Release the intact loop on commitment without assuming any "
        "kinetic advantage from closure."
    )


class FactorAccess(Component):
    source = "Allow two unit requests per T across linear and looped templates."
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


message, loop, scanning, engaged, precursor = (
    cell.stock(cytosol, name, U) for name in (
        "cp_mrna_eif4e_pabp", "cp_mrna_closed_loop", "cp_scanning",
        "cp_ribosomes", "ceruloplasmin_precursor",
    )
)
close = CloseLoop(cap=message, partner=cap.scaffold, occupied=loop)
initiation = ClosedInitiation(template=loop, ribosome=tr.free, accessory=accessory,
                              helicase=active, initiator=ready, discharged=spent,
                              occupied=scanning, engaged=engaged)
# Only the completion leg is used. A scanning complex is required for each start.
completion = tr.Translation(message=loop, free=tr.free, engaged=engaged, product=precursor,
                            loading=0 / (U * T)).named("translate_cp")
loss = degradation(precursor, 0.05 / T, source="Assume precursor lifetime 20 T.")
parts: tuple[Component, ...] = (FactorAccess(pool=accessory), close, initiation, completion, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, loop, scanning, engaged, precursor)}
