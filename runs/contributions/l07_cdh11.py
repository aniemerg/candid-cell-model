"""Conditional CDH11 transcript supply for the shared cadherin pathway.

R-HSA-9761025 and R-HSA-9761027. PMID 24130169 promoter binding
and expression data motivate cooperative occupancy. Transfer that
sign only as a hypothesis in a permissive mesenchymal context. Count
one effective ZEB2 and one Sp1 per responding site. Use the canonical
message only, lumping processing and export. The splice variant retains
its independent pulse. No implication for cell behavior.

Allocate 0.001 U competent promoter weight from background Pol II and
compare equal Sp1 with and without available ZEB2. Each occupied site
reserves both factors from CDH1. Follow canonical message entering the
existing miR-200c and ribosome routes, then pro-CDH11 export. Free and
bound promoter sum to the supplied cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_zeb2 import zeb2
from runs.contributions.l06_cdh11 import message
from runs.contributions.l07_lrrfip1 import sp1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class CadherinPair(Component):
    source = "R-HSA-9761025. Borrow CDH1 binding and release scales at unit factor inputs."
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=encounter * first * second * ac.recruitable.of(vacant, opened, closed),
        per_cycle=[spend(1, first), spend(1, second), spend(1, vacant), form(1, bound)],
    )
    leave = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, vacant), form(1, first), form(1, second)],
    )


class CadherinMessage(MNTTemplate):
    source = "R-HSA-9761027. Assume one background transcription weight per occupied site."


vacant = cell.stock(nucleus, "cdh11_vacant", U)
bound = cell.stock(nucleus, "cdh11_zeb2_sp1", U)
start: dict[Stock, Quantity] = {vacant: 0 * U, bound: 0 * U}
binding = CadherinPair(
    first=zeb2, second=sp1, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed,
)
output = CadherinMessage(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=bound, message=message,
)
parts: tuple[Component, ...] = (
    binding, output, RemodelerAccess(pool=zeb2).named("zeb2_access"),
    pt.synthesis(zeb2, 0 * U / T, source="Retain the existing optional ZEB2 pulse."),
    pt.degradation(zeb2, 0.1 / T, source="Borrow ZEB1 free lifetime of 10 T."),
)
