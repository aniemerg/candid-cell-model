"""R-HSA-75820. PMC317244 supports GSK3B phosphorylation of
CDK4-associated cyclin D1. Use the accessible nuclear kinase pool
subject to FRAT export. Compare UBTF activation and partition of
pT286 cyclin between AMBRA1 and CRM1. Keep CDK4 Thr172 phosphate
on the released monomer. Do not send it back through CAK here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_frat1 import kinase
from runs.contributions.l05_ubtf import active, atp_c, adp_c
from runs.contributions.l09_ambra1 import cyclin
from runs.contributions.l09_fbxo4 import CyclinExit, pore, outside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CyclinDMark(Component):
    source = (
        "Assume one ATP per T286 mark at 1/(U² T) as for CAK in "
        "l02_cdk4_release. Preserve the CDK4 complex until a separate "
        "1/T dissociation. Assume no further kinase output from marked "
        "pairs over this interval. These are illustrative timing choices."
    )
    kinase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    prime = cycle(rate=activity * kinase * pair * atp,
                  per_cycle=[move(1, pair, marked), move(1, atp, adp)], publish_extent=True)
    separate = cycle(rate=off * marked, per_cycle=[move(1, marked, client), form(1, released)])


marked = cell.stock(nucleus, "ccnd1_pt286_cdk4_pt172", U)
released = cell.stock(nucleus, "released_cdk4_pt172", U)
# R-HSA-75822, PMID 9372967. Export competes with nuclear
# dissociation. Count one cyclin, one CDK4 and two phosphates in
# bound, arrived and intact. RanBP2 returns the same stripped
# transport unit as the free pT286 route.
bound = cell.stock(nucleus, "xpo1_ran_ccnd1_cdk4", U)
arrived = cell.stock(cytosol, "xpo1_ran_ccnd1_cdk4", U)
intact = cell.stock(cytosol, "ccnd1_pt286_cdk4_pt172", U)
mobile = cell.stock(cytosol, "released_cdk4_pt172", U)


class ExportedPairRelease(Component):
    source = "Borrow nuclear 1/T separation. Only free exported cyclin can engage FBXO4."
    pair: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    off = parameter(1 / T, nonnegative=True)
    release = cycle(rate=off * pair, per_cycle=[move(1, pair, client), form(1, kinase)], publish_extent=True)


parts: tuple[Component, ...] = (
    Access(pool=marked).named("pt286_pair_access"),
    Access(pool=bound).named("pt286_pair_exit_access"),
    CyclinExit(bound=bound, cargo=marked, receptor=pore.xpo1, ran=pore.ran_gtp,
               arrived=arrived, ranbp2=pore.ranbp2, stripped=pore.stripped,
               outside=intact).named("export_ccnd1_cdk4"),
    ExportedPairRelease(pair=intact, client=outside, kinase=mobile),
    CyclinDMark(kinase=kinase, pair=active, marked=marked, client=cyclin, released=released,
                atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (marked, released, bound, arrived, intact, mobile)}
