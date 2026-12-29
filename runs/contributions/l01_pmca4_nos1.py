"""R-HSA-5617178, PMID 23549614 and PMID 19278978. PMCA4b
association restrains NOS1. Select the activated pump cohort and
unmarked PDZ-competent NOS1. Approximate local calcium depletion
by complete suppression of coupled NOS1 output while docked, with
bulk calcium still driving pump flux. This limit requires permissive
ATP during the pulse. No microdomain concentration inferred.

At matched surface ATP2B4 compare docking versus zero association
for NOS1 and guanylate cyclase output. Sum bound and free pump
transport, one ATP per exported calcium. Count bound once in pump
and mature NOS1 dimer balances. Dissociate before closing, marking
or retirement. Free access supplied by l08_pmca4 and l11_akt_nos1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l08_pmca4 as pm
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l11_nos1 import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PumpDock(TransContact):
    source = (
        "Assume one active pump per dimer, 1/(U T) association "
        "and 2 T residence shorter than the 20 T pump reset scale. "
        "Retain free PMCA4b ATP and calcium dependence unchanged."
    )


held = cell.stock(cytosol, "active_pmca4b_nos1_dimer", U)
parts: tuple[Component, ...] = (
    PumpDock(receptor=pm.active, sites=enzyme, occupied=held),
    pm.Pmca4Export(active=held, cyt=pm.calcium, bath=pm.bath, atp=pm.atp_c,
                   adp=pm.adp_c, pi=pm.phosphate_c).named("pmca4b_nos1_export"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
