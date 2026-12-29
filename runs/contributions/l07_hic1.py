"""HIC1 K314 choice links p300, SIRT1 and PIAS1 to CCND1 H3ac.

R-HSA-4090281, PMID 17283066 support alternative acetylation and
SUMOylation. Select PIAS1 and p300, with rapid access of free tagged
HIC1 to the SENP2-like editing pool. PMID 20547755 reports HIC1-MTA1
on CCND1 in quiescent WI38 cells. Supply a competent HIC1 pulse only
in that context. Assume an MTA1-containing new core, selecting the
SUMO-enhanced increment in recruitment and omitting basal association.

Approximate local targeting by a preference for unoccupied acetylated
CCND1 sites. Erasing one site competes with Sp1 and SP3 capture.
Count recruited material against the new core inventory and against
SUMO1, requiring dissociation before editing. No extra HIC1 synthesis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l07_sirt1 as s, l09_taf1 as promoter
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_k18 import K18Writing, coa, donor
from runs.contributions.l07_nurd_bridge import core
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l08_hnrnpc import PoreSumoylation, protease
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l10_pias1 import pias1
from runs.nuclear_inventory import cell, nucleus


class Hic1Sumo(PoreSumoylation):
    source = "Select PIAS1. Borrow 1/T unit-input transfer and 0.5/T editing at unit pore protease."


class Hic1Ac(K18Writing):
    source = "PMID 17283066. Assume K314 transfer at EP300 H3K18 scale."


class Hic1Reset(s.H4K16Turnover):
    source = "PMID 17283066. Borrow SIRT1 H4K16 kinetics and NAD balance."


class Hic1Recruitment(BAF45Binding):
    source = "PMID 20547755. Assume 1/(U T) association and 2 T residence."


class CyclinErasure(Component):
    source = "Assume NuRD 0.4/(U T) effective local erasure, with buffered water."
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    k = parameter(0.4 / (U * T), nonnegative=True)
    erase = cycle(rate=k * enzyme * marked,
                  per_cycle=[move(1, marked, bare), form(1, acetate)], publish_extent=True)


factor = cell.stock(nucleus, "quiescent_hic1", U)
ac = cell.stock(nucleus, "hic1_k314ac", U)
tagged = cell.stock(nucleus, "sumo1_hic1", U)
bound = cell.stock(nucleus, "sumo1_hic1_mta1_core", U)
acetate = cell.stock(nucleus, "ccnd1_released_acetate", U)
parts: tuple[Component, ...] = (
    Hic1Sumo(ligase=pias1, protease=protease, client=factor, tagged=tagged,
             donor=charged, e2=free, sumo=released),
    Hic1Ac(enzyme=p300, acceptor=factor, marked=ac, donor=donor, coa=coa),
    Hic1Reset(enzyme=s.sirt1, modified=ac, available=factor, cofactor=s.nad,
              released=s.nicotinamide, acetyl_product=s.acetyl_adpr),
    Hic1Recruitment(scaffold=core, partner=tagged, assembled=bound),
    CyclinErasure(enzyme=bound, marked=promoter.marked, bare=promoter.plain, acetate=acetate),
    RemodelerAccess(pool=factor).named("hic1_k314_access"),
    RemodelerAccess(pool=tagged).named("sumo1_hic1_access"),
)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in (factor, ac, tagged, bound, acetate)}
