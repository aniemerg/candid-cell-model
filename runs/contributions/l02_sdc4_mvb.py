"""P31431. Internalized SDC4 with FGF2 and FGFR1 enters the
syntenin and ALIX budding route.

PMID 22660413 (Baietti 2012): syndecans and their adaptor syntenin
control exosome formation. Syntenin binds ALIX through LYPX(n)L
motifs and supports inward budding of endosomal membranes. The route
needs heparan sulfate, syndecans, ALIX and ESCRT and shapes how FGF
signals spread. PMID 12842047 (Kang 2003, crystal structures): the
syntenin PDZ2 domain binds a syndecan C-terminal peptide. The
abstracts name no syndecan paralog and give no rates. Applying the
route to SDC4 is the UniProt function statement for P31431.

Redistribution. l02_sdc4_fgf2 ended at a macropinosome holding
SDC4, FGF2 and FGFR1. That unit now reversibly takes one syntenin
from the pool shared with SDC1 sorting and heparanase uptake, then
one ALIX from the pool shared with SDC1 budding and annexin A7
repair, and buds into the internal secretory MVB cargo of
l11_rab27b. Rab27B delivery and VAMP5 release then carry it out.
Syntenin and ALIX leave their free pools with each packaged unit, as
in l12_sdc1_mvb. Compare SDC1 packaging, free syntenin and ALIX,
MVB cargo and released cargo at matched SDC1 input as the SDC4, FGF2
and FGFR1 uptake varies.

Assumed: one syntenin and one ALIX per unit although it holds two
tails, heparan sulfate competence from the bound FGF2, permissive
ESCRT. Units that are not captured stay in the macropinosome pool as
before. No particle number or ectodomain state is inferred. All
pools start empty. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_sdc4_fgf2 import internal as endosomal
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rab27b import internal as mvb_cargo
from runs.contributions.l12_sdc1_mvb import TailBinding, alix, syntenin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalBudding(Component):
    source = (
        "PMID 22660413. Borrow the lumped 1/(U T) ALIX recruitment and "
        "budding of the SDC1 route. Tail binding uses its 1/(U T) "
        "association and 2 T residence through the shared TailBinding. "
        "The coefficient absorbs ESCRT-III and VPS4 steps. No "
        "replenishment of syntenin or ALIX here."
    )
    adapted: Stock = reads_amount(U)
    alix: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    bud = cycle(rate=capture * adapted * alix,
                per_cycle=[move(1, adapted, cargo), spend(1, alix)], publish_extent=True)


adapted = cell.stock(cytosol, "sdc4_fgf2_syntenin_complex", U)
parts: tuple[Component, ...] = (
    Access(pool=adapted).named("l02b_adapted_sdc4_fgf2_access"),
    TailBinding(scaffold=endosomal, partner=syntenin,
                assembled=adapted).named("l02b_sdc4_mvb_tailbinding"),
    EndosomalBudding(adapted=adapted, alix=alix, cargo=mvb_cargo).named("l02b_sdc4_mvb_budding"),
)
# Adapted holds one macropinosome unit (two each of SDC4, FGF2 and
# FGFR1) and one syntenin. Each MVB cargo unit made here also holds
# one ALIX.
start: dict[Stock, Quantity] = {adapted: 0 * U}
