"""SATB1 transiently reserves PIAS1 before a SUMO1-dependent PML visit.

R-HSA-4615905, PMID 18408014 and 20351170. Supply only a binding-
competent, hypophosphorylated SATB1 pulse. Select one PIAS1 per
client and lump rapid PML body localization with conjugation. Assume
buffered PML and reversible release by deconjugation as for NR5A2.
Keep the client intact throughout this short physiological interval.

Binding reduces free ligase even at low donor, whereas a completed
visit competes with NAB1 licensing for a charged UBC9. Count SATB1
across free, complexed and PML-associated forms. The latter holds
one SUMO1 until editing and no longer holds PIAS1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l10_pias1 import pias1
from runs.contributions.l10_senp import senp2
from runs.nuclear_inventory import cell, nucleus


class Satb1Binding(BAF45Binding):
    source = "PMID 20351170. Assume 1 T encounter at unit PIAS1 and 2 T residence."


class Satb1Conjugation(Component):
    source = "Borrow PIAS1 1/T at unit charged UBC9 after capture and assume 0.5/T editing at 0.5 U SENP2."
    available: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    reservoir: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    protease: Stock = reads_amount(U)
    off = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=k * bound * loaded,
                per_cycle=[move(1, bound, reservoir), form(1, ligase), move(1, loaded, spent)],
                publish_extent=True)
    edit = cycle(rate=off * protease * reservoir, per_cycle=[move(1, reservoir, available), form(1, sumo)])


available = cell.stock(nucleus, "hypophosphorylated_satb1", U)
bound = cell.stock(nucleus, "pias1_satb1", U)
reserve = cell.stock(nucleus, "pml_sumo1_satb1", U)
parts: tuple[Component, ...] = (
    Satb1Binding(scaffold=pias1, partner=available, assembled=bound),
    Satb1Conjugation(available=available, bound=bound, reservoir=reserve, ligase=pias1,
                     loaded=charged, spent=free, sumo=released, protease=senp2),
    RemodelerAccess(pool=pias1).named("pias1_access"),
    RemodelerAccess(pool=bound).named("pias1_satb1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (available, bound, reserve)}
