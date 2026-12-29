"""NFE2L2:MAFG on the TKT element raises apo-transketolase supply.

Reactome R-HSA-9761834, nucleoplasm, in the pathway of R-HSA-9761812
(G6PD), R-HSA-9761828 (PGD) and R-HSA-9761830 (TALDO1). PMID
22789539, human A549 cells: NRF2 with small MAF occupies antioxidant
response elements of the pentose phosphate genes, TKT among them,
and their messages fall when NRF2 is removed. No occupancy or rate
constant is given.

Follow l10_g6pd_bre, l10_pgd_are and l10_taldo1_are. The acetylated
NFE2L2:MAFG dimer of l07_mafg binds an optional TKT element, CREBBP
joins the bound site, and the message raises the one existing
transketolase supply in l10_tkt by up to twofold.

Limiting free partner. The acetylated NFE2L2:MAFG dimer, and behind
it free MAFG and KEAP1-controlled NFE2L2. Each TKT element holds one
dimer that the NQO1, G6PD, PGD, TALDO1 and HMOX1 elements then lack,
and one CREBBP. Downstream. The supply makes apo sites. Each must
take one thiamine diphosphate before it works, so induction also
draws on the TPK1 cofactor pool, and only loaded sites add to the
xylulose 5-phosphate and ribose 5-phosphate exchange.

At fixed acetylated NFE2L2 and limiting MAFG, supply 0.001 U TKT
element and compare apo and loaded sites, free thiamine diphosphate
and pentose exchange with and without it. One NFE2L2 and one MAFG
per bound element, CREBBP only on productive sites. Implemented
from the equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l10_tkt as ketolase
from runs.contributions.l10_g6pd_bre import (
    ac, pt, n, pair, crebbp, RemodelerAccess, tx, tr,
)
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class TktSite(n.NqoSite):
    source = (
        "R-HSA-9761834, PMID 22789539, NRF2 and small MAF occupancy at "
        "the TKT element in A549 cells. Use the existing acetylated "
        "dimer as the accessible cohort. A TKT-specific acetylation "
        "requirement is unproven. Assume the G6PD element contacts, "
        "1/(U T) binding and 0.5/T release, gated by open chromatin."
    )


class TktOutput(n.NqoOutput):
    source = (
        "Borrow the G6PD Pol II fraction and rapid processing. CREBBP "
        "recruitment is transferred from the G6PD and PGD elements and "
        "is assumed for TKT. Raise the existing effective apo site "
        "supply of l10_tkt by up to twofold with an assumed 0.001 U "
        "message midpoint. That supply absorbs translation, folding and "
        "dimer assembly. Cofactor loading stays with l10_tkt."
    )


site, occupied, productive = (
    cell.stock(nucleus, name, U) for name in
    ("tkt_are", "tkt_nrf2_mafg", "tkt_nrf2_mafg_crebbp")
)
message = cell.stock(cytosol, "tkt_inducible_mrna", U)
inactive = cell.stock(cytosol, "tkt_inactive_mrna", U)
supply, = (item for item in ketolase.parts
           if isinstance(item, pt.Synthesis) and item.protein.key == ketolase.apo.key)
parts: tuple[Component, ...] = (
    TktSite(free=pair, vacant=site, bound=occupied, opened=ac.opened,
            closed=ac.closed).named("l10_tkt_are_binding"),
    RemodelerAccess(pool=occupied).named("l10_tkt_are_access"),
    n.NqoContact(reader=crebbp, free=occupied, bound=productive).named("l10_tkt_crebbp"),
    TktOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=productive, message=message).named("l10_tkt_are_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l10_tkt_decay"),
    n.NqoSupply(supply=supply.produce, message=message).named("l10_tkt_induction"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, occupied, productive, message, inactive)}
