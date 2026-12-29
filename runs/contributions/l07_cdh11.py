"""Conditional CDH11 transcript supply for the shared cadherin pathway.

R-HSA-9761025 and R-HSA-9761027. PMID 24130169 promoter binding
and expression data motivate cooperative occupancy. Transfer that
sign only as a hypothesis in a permissive mesenchymal context. Count
one effective ZEB2 and one Sp1 per responding site. Use the canonical
message only, lumping processing and export. The splice variant retains
its independent pulse. No implication for cell behavior.

Allocate 0.001 U competent promoter weight from background Pol II and
compare equal Sp1 with and without available ZEB2. Both soluble pairs and occupied sites
reserve both factors from CDH1. Follow canonical message entering the
existing miR-200c and ribosome routes, then pro-CDH11 export. Free and
bound promoter sum to the supplied cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l04_zeb2 import zeb2
from runs.contributions.l06_cdh11 import message
from runs.contributions.l07_lrrfip1 import sp1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class CadherinMessage(MNTTemplate):
    source = "PMID 24130169. Assume one background transcription weight per occupied site."


vacant = cell.stock(nucleus, "cdh11_vacant", U)
bound = cell.stock(nucleus, "cdh11_zeb2_sp1", U)
start: dict[Stock, Quantity] = {vacant: 0 * U, bound: 0 * U}
output = CadherinMessage(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=bound, message=message,
)


class ZebSp1Assembly(Component):
    source = (
        "R-HSA-9761027, PMID 22227038. Assume protection from Sp1 "
        "turnover while paired, even before promoter contact. Borrow "
        "1 T association at unit concentration and 2 T residence. "
        "Use competence 1 for the permissive cohort and 0 otherwise. "
        "Compare free plus paired plus promoter-associated Sp1 under "
        "equal supply. Free Sp1 remains available to PDGFA and CDH1."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    competence = parameter(0, within=(0, 1))
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    join = cycle(
        rate=competence * encounter * first * second,
        per_cycle=[spend(1, first), spend(1, second), form(1, assembled)],
    )
    leave = cycle(
        rate=release * assembled,
        per_cycle=[spend(1, assembled), form(1, first), form(1, second)],
    )


class CadherinPair(PromoterBinding):
    source = "R-HSA-9761025. Borrow CDH1 binding and release scales for preformed pairs."


pair = cell.stock(nucleus, "zeb2_sp1", U)
start[pair] = 0 * U
assembly = ZebSp1Assembly(first=zeb2, second=sp1, assembled=pair)
binding = CadherinPair(
    free=pair, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed,
)
parts: tuple[Component, ...] = (
    assembly, binding, output, RemodelerAccess(pool=zeb2).named("zeb2_access"),
    RemodelerAccess(pool=pair).named("zeb2_sp1_access"),
    pt.synthesis(zeb2, 0 * U / T, source="Retain the existing optional ZEB2 pulse."),
    pt.degradation(zeb2, 0.1 / T, source="Borrow ZEB1 free lifetime of 10 T."),
)
