"""Follow a finite Sonic hedgehog precursor pulse through the ER.

At equal HHAT and sterol supplies compare COPII occupancy and HRD1
clearance with and without SHH. Count cholesterol on each N fragment
and one palmitate on each dual-modified form. C fragments enter the
shared ERAD client pool. Stop at surface arrival.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l09_erad import presented
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_hhat import DhhPalmitoylation, enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ShhCleavage(Component):
    source = (
        "Q15465 RHEA:59504 and PMC3051819 ER self-processing with "
        "C-terminal disposal by ERAD. Assume rapid client presentation "
        "and one sterol per processed precursor. Borrow DHH 0.2/T "
        "at unit cholesterol and two pools/T access for loss plus "
        "cleavage. Use processed SHH for HHAT (PMID 18534984), "
        "dilute competing acceptors, one COPII slot per lipidated chain."
    )
    precursor: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=limit * precursor, grant=proportional)
    activity = parameter(0.2 / (U * T), nonnegative=True)
    process = cycle(
        rate=activity * precursor * sterol,
        per_cycle=[spend(1, precursor), spend(1, sterol), form(1, fragment), form(1, client)],
        publish_extent=True,
    )


precursor, fragment, dual, loaded, outbound, golgi, surface = (
    cell.stock(cytosol, "shh_" + state, U) for state in
    ("er_intact", "cholesteryl_n", "dual_er", "dual_copii", "dual_outbound", "dual_golgi", "dual_surface")
)
route = ShhCleavage(precursor=precursor, sterol=cholesterol, fragment=fragment, client=presented)
modify = DhhPalmitoylation(enzyme=enzyme, fragment=fragment, donor=acyl_c, released=coa,
                           product=dual).named("shh_palmitoylation")
export = coat.Budding(cargo=dual, capacity=coat.free, loaded=loaded, outbound=outbound,
                      arrived=golgi).named("dual_shh_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("dual_shh_surface")
supply = synthesis(precursor, 0 * U / T, source="No additional competent precursor after delivery.")
loss = degradation(precursor, 0.05 / T, source="Assume slow unrelated loss on HHAT lifetime scale.")
# PTCH1 recognition and GPC5 docking (l02_gpc5) both draw on surface SHH.
parts: tuple[Component, ...] = (route, modify, export, delivery, supply, loss,
                                 Access(pool=surface).named("shh_dual_surface_access"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, fragment, dual, loaded, outbound, golgi, surface)}
