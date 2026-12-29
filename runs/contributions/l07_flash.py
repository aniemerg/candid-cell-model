"""PIAS1 and PIAS4 compete for the major SUMO1 site on FLASH.

R-HSA-5228521, PMID 19615980 and PMC3050860. Explicit PIAS1 contact
precedes K1813 transfer. PIAS4 uses the free substrate directly in
the rapid encounter limit. Resolve the soluble cofactor fraction
outside U7 processing. No inferred MYB output, obligatory localization
change or effect on the buffered histone RNA processing machinery.

At equal FLASH compare low and high charged UBC9. Binding alone
withholds PIAS1 from receptor licensing. Transfer by either route
produces an editing substrate unavailable for further PIAS1 capture.
Count free, paired and marked FLASH together. Each tag discharges
one UBC9. Edited SUMO1 must pass through the existing recharge route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_satb1 import Satb1Binding
from runs.contributions.l07_topors import Sin3aReset
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l09_pias4 import VhlSumoylation, active as pias4
from runs.contributions.l10_pias1 import pias1
from runs.contributions.l10_senp import senp1
from runs.nuclear_inventory import cell, nucleus


class FlashContact(Satb1Binding):
    source = "PMC3050860. Borrow SATB1 1/(U T) capture and 2 T residence."


class FlashConjugation(Component):
    source = "PMC3050860. Borrow SATB1 transfer scale for the bound PIAS1 assembly."
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=k * bound * loaded,
                per_cycle=[move(1, bound, marked), form(1, ligase), move(1, loaded, spent)],
                publish_extent=True)


class FlashAlternate(VhlSumoylation):
    source = "PMID 19615980. Use the PIAS4 VHL scale of 1/(U² T) per accessible FLASH."


class FlashEdit(Sin3aReset):
    source = "PMID 19615980. Assume SENP1 editing at 1/(U T), without assigning reporter effects."


available = cell.stock(nucleus, "soluble_casp8ap2", U)
bound = cell.stock(nucleus, "pias1_casp8ap2", U)
tagged = cell.stock(nucleus, "sumo1_casp8ap2_k1813", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (available, bound, tagged)}
parts: tuple[Component, ...] = (
    FlashContact(scaffold=pias1, partner=available, assembled=bound),
    FlashConjugation(bound=bound, marked=tagged, ligase=pias1, loaded=charged, spent=free),
    FlashAlternate(ligase=pias4, donor=charged, discharged=free, client=available, modified=tagged),
    FlashEdit(protease=senp1, tagged=tagged, plain=available, sumo=released),
    RemodelerAccess(pool=available).named("flash_access"),
    RemodelerAccess(pool=bound).named("flash_pias1_access"),
)
