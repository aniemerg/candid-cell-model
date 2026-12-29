"""FOXA2 occupancy routes CDH1 promoter time to activated transcription.

R-HSA-9765371, PMID 31957176 and 25779673. Borrow the direction
of human epithelial cell-line promoter data for a conditional normal
epithelial cohort. Treat the whole promoter as one footprint: bound
FOXA2 excludes ZEB and PRC2 in this approximation. No additional
ZEB expression effect. Count FOXA2-bound sites in the 0.001 U total.

Only the occupied fraction earns the higher transcription weight.
It has left the basal l04_zeb2 template pool. Both routes supply the
same nuclear RNA, export and translation into the pro-CDH1 pathway.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_zeb2 as cdh, transcription as tx
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Foxa2Binding(PromoterBinding):
    source = "R-HSA-9765371. Borrow ZEB2 open-dependent encounter and 2 T residence."


class ActivatedCadherin(Component):
    source = (
        "Assume twice the basal weight per occupied promoter, up to "
        "0.002 U of background Pol II allocation. Preserve opening gate."
    )
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    pol: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    gain = parameter(2, nonnegative=True)
    produce = flow(source=external("implicit_nucleotides"), target=rna,
                   rate=ac.elongation.turnover * pol * gain * ac.recruitable.of(bound, opened, closed)
                   / (actb + aldh2 + 1 * U), publish_total=True)


factor = cell.stock(nucleus, "free_foxa2", U)
bound = cell.stock(nucleus, "cdh1_foxa2", U)
parts: tuple[Component, ...] = (
    Foxa2Binding(free=factor, vacant=cdh.vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    ActivatedCadherin(bound=bound, opened=ac.opened, closed=ac.closed, pol=ac.productive,
                      actb=tx.actb_available, aldh2=tx.aldh2_available, rna=cdh.rna),
    RemodelerAccess(pool=factor).named("foxa2_access"),
    synthesis(factor, 0 * U / T, source="Conditional epithelial FOXA2 pulse."),
    degradation(factor, 0.1 / T, source="Borrow 10 T free transcription factor lifetime from MNT."),
)
start: dict[Stock, Quantity] = {factor: 0 * U, bound: 0 * U}
