"""NFE2L2:MAFG on the TALDO1 element raises transaldolase supply.

Reactome R-HSA-9761830, nucleoplasm, with R-HSA-9761812 (G6PD) and
R-HSA-9761828 (PGD) in the same pathway. PMID 22789539, human A549
cells: NRF2 with small MAF occupies antioxidant response elements of
the pentose phosphate genes, TALDO1 among them, and their messages
fall when NRF2 is removed. No occupancy or rate constant is given.

Follow l10_g6pd_bre and l10_pgd_are. The acetylated NFE2L2:MAFG
dimer of l07_mafg binds an optional TALDO1 element, CREBBP joins the
bound site, and the message it gives raises the one existing TALDO1
supply in l10_shpk by up to twofold.

Limiting free partner. The acetylated NFE2L2:MAFG dimer, and behind
it free MAFG and KEAP1-controlled NFE2L2. Each TALDO1 element holds
one dimer that the NQO1, G6PD, PGD and HMOX1 elements then lack, and
one CREBBP that other acetylation clients lack. Downstream. More
TALDO1 speeds the sedoheptulose 7-phosphate and glyceraldehyde
3-phosphate exchange with erythrose 4-phosphate and fructose
6-phosphate in l10_shpk, next to transketolase.

At fixed acetylated NFE2L2 and limiting MAFG, supply 0.001 U TALDO1
element and compare TALDO1 amount, heptose exchange and NQO1, G6PD
and PGD induction with and without it. One NFE2L2 and one MAFG per
bound element, CREBBP only on productive sites. Implemented from the
equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l10_shpk as heptose
from runs.contributions.l10_g6pd_bre import (
    ac, pt, n, pair, crebbp, RemodelerAccess, tx, tr,
)
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Taldo1Site(n.NqoSite):
    source = (
        "R-HSA-9761830, PMID 22789539, NRF2 and small MAF occupancy at "
        "the TALDO1 element in A549 cells. Use the existing acetylated "
        "dimer as the accessible cohort. A TALDO1-specific acetylation "
        "requirement is unproven. Assume the G6PD element contacts, "
        "1/(U T) binding and 0.5/T release, gated by open chromatin."
    )


class Taldo1Output(n.NqoOutput):
    source = (
        "Borrow the G6PD Pol II fraction and rapid processing. CREBBP "
        "recruitment is transferred from the G6PD and PGD elements and "
        "is assumed for TALDO1. Raise the existing effective TALDO1 "
        "supply of l10_shpk by up to twofold with an assumed 0.001 U "
        "message midpoint. That supply absorbs translation and folding. "
        "No change to catalytic turnover or protein loss."
    )


site, occupied, productive = (
    cell.stock(nucleus, name, U) for name in
    ("taldo1_are", "taldo1_nrf2_mafg", "taldo1_nrf2_mafg_crebbp")
)
message = cell.stock(cytosol, "taldo1_inducible_mrna", U)
inactive = cell.stock(cytosol, "taldo1_inactive_mrna", U)
supply, = (item for item in heptose.parts
           if isinstance(item, pt.Synthesis) and item.protein.key == heptose.taldo1.key)
parts: tuple[Component, ...] = (
    Taldo1Site(free=pair, vacant=site, bound=occupied, opened=ac.opened,
               closed=ac.closed).named("l10_taldo1_are_binding"),
    RemodelerAccess(pool=occupied).named("l10_taldo1_are_access"),
    n.NqoContact(reader=crebbp, free=occupied, bound=productive).named("l10_taldo1_crebbp"),
    Taldo1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=productive, message=message).named("l10_taldo1_are_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l10_taldo1_decay"),
    n.NqoSupply(supply=supply.produce, message=message).named("l10_taldo1_induction"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, occupied, productive, message, inactive)}
