"""Compare closed-loop CP recruitment with the linear MAP1B pulse.
Looped and scanning messages each retain one eIF4G. Count initiating
and elongating ribosomes separately. Track a precursor only, without
assigning a GPI isoform or duplicating l05_cp surface enzyme supply.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions import l05_cap as cap, translation as tr
from runs.contributions.l05_eif4a import active
from runs.contributions.l05_exchange import ready, spent
from runs.contributions.l06_linear import LinearInitiation, accessory, eif1, eif1a, eif3, spent_factor
from runs.contributions.l05_cdh1_translation import eif5, factor
from runs.contributions.l05_processome import spare
from runs.contributions.l10_cyclase import gtp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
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
        "unit scaling as l06_linear, including eIF1 retention. eIF4A and ATP support scanning as in R-HSA-72621, "
        "eIF3 held through recognition, EIF1AX retained through joining. Borrow eIF5 and eIF5B steps of R-HSA-72697 and l06_linear. "
        "Release the intact loop on commitment without assuming any "
        "kinetic advantage from closure."
    )


class FactorAccess(Component):
    source = "Allow two unit requests per T across linear and looped templates."
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


class ChainCompletion(Component):
    source = "Borrow tr.Translation completion only, with initiation through 48S."
    engaged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    complete = cycle(rate=turnover * engaged,
                     per_cycle=[move(1, engaged, free), form(1, product)], publish_extent=True)


recognized = cell.stock(cytosol, "cp_48s", U)
small = cell.stock(cytosol, "cp_loop_post_recognition_40s", U)
joined = cell.stock(cytosol, "cp_loop_joined_eif5b_80s", U)
message, loop, scanning, engaged, precursor = (
    cell.stock(cytosol, name, U) for name in (
        "cp_mrna_eif4e_pabp", "cp_mrna_closed_loop", "cp_scanning",
        "cp_ribosomes", "ceruloplasmin_precursor",
    )
)
close = CloseLoop(cap=message, partner=cap.scaffold, occupied=loop)
initiation = ClosedInitiation(scaffold=eif3, eif1=eif1, eif1a=eif1a, template=loop, ribosome=tr.free, accessory=accessory,
                              helicase=active, initiator=ready, discharged=spent,
                              occupied=scanning, engaged=engaged, recognized=recognized,
                              small=small, large=spare, eif5=eif5, factor=factor,
                              gtp=gtp, spent_factor=spent_factor, joined=joined,
                              atp=atp_c, adp=adp_c, pi=phosphate_c)
# Only the completion leg is used. A scanning complex is required for each start.
completion = ChainCompletion(free=tr.free, engaged=engaged, product=precursor)
loss = degradation(precursor, 0.05 / T, source="Assume precursor lifetime 20 T.")
parts: tuple[Component, ...] = (FactorAccess(pool=accessory), close, initiation, completion, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, loop, scanning, recognized, small, joined, engaged, precursor)}
