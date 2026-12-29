"""OmniPath Q13237 to Q03393, PMID 10531334.
At matched GCH1 and PTS input vary cGMP and compare SPR
substrate delivery. Count one PTS site before and after marking.
One ATP spent on Ser19, one triphosphate released per catalytic
event independently of phosphorylation. Both states can work.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l10_pts as pts, l12_prkg2 as pkg
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Ser19Transfer(pkg.ApicalMarking):
    source = (
        "PMID 10531334 recombinant human PTS Ser19 phosphorylated "
        "by cGKII. Assume soluble PTS accesses apical kinase with "
        "l12_prkg2 two-site cGMP activation and unit transfer scale."
    )


class MarkedSynthase(Component):
    source = (
        "PMID 10531334 Ser19 substitution lowered cellular activity "
        "despite retained recombinant activity. Treat l10_pts as "
        "unmarked baseline. Assume 1.5-fold cellular turnover for "
        "marked sites at unchanged 0.081 U apparent Km. Do not "
        "identify substitution with dephosphorylation. Assume "
        "2 T mean mark lifetime before pooled phosphate removal."
    )
    active: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    triphosphate: Stock = reads_amount(U)
    gain = parameter(1.5, nonnegative=True)
    reverse = parameter(0.5 / T, nonnegative=True)
    erase = cycle(rate=reverse * active, per_cycle=[move(1, active, basal), form(1, pi)])
    convert = cycle(rate=gain * pts.route.turnover * active * intermediate / (0.081 * U + intermediate),
                    per_cycle=[move(1, intermediate, product), form(1, triphosphate)], publish_extent=True)


marked = cell.stock(pts.cytosol, "pts_ps19", U)
parts: tuple[Component, ...] = (
    Ser19Transfer(kinase=pkg.kinase, cyclic=pkg.cgmp, free=pts.pts, marked=marked,
                  atp=pkg.atp_c, adp=pkg.adp_c),
    MarkedSynthase(active=marked, basal=pts.pts, pi=phosphate_c,
                   intermediate=pts.dhntp, product=pts.precursor, triphosphate=pts.p3),
    Access(pool=pts.pts).named("unmarked_pts_access"),
    Access(pool=marked).named("pts_ps19_access"),
    degradation(marked, 0.1 / T, source="Retain l10_pts loss at either occupancy."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
