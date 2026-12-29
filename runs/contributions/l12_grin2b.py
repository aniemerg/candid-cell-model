"""Conditional GluN2B-containing synapse. PMID 24607229, rodent
neurons: CDK5 phosphorylation of GluN2B Ser1116 opposes surface
expression. CDK5R1 supplies p35 in the shared active enzyme.
Represent the net effect as delayed forward delivery, an assumed
location of control. No specific vesicle or channel current implied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_dcx import kinase
from runs.contributions.l02_shank1 import accessible
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReceptorDelivery(Component):
    source = (
        "Count assembled receptors by one accessible GluN2B tail each, "
        "in cytosolic equivalents as in l02_shank1. Assume abundant "
        "PSD95/GKAP so each arrival presents one SHANK1 site. Borrow "
        "l01_dcx unit-input transfer and SHANK docking time at 1 U "
        "for delivery. Assume marked receptors wait for effective "
        "phosphatase recovery (mean 4 T) before delivery."
    )
    ready: Stock = reads_amount(U)
    delayed: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ready, capacity=limit * ready, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    recovery = parameter(0.25 / T, nonnegative=True)
    arrival = parameter(1 / T, nonnegative=True)
    mark = cycle(rate=transfer * enzyme * ready * atp,
                 per_cycle=[move(1, ready, delayed), move(1, atp, adp)], publish_extent=True)
    restore = cycle(rate=recovery * delayed, per_cycle=[move(1, delayed, ready), form(1, pi)])
    deliver = flow(source=ready, target=surface, rate=arrival * ready, publish_total=True)


ready = cell.stock(cytosol, "nmdar_glun2b_delivery_ready", U)
delayed = cell.stock(cytosol, "nmdar_glun2b_pser1116", U)
parts: tuple[Component, ...] = (
    ReceptorDelivery(ready=ready, delayed=delayed, surface=accessible, enzyme=kinase,
                     atp=atp_c, adp=adp_c, pi=phosphate_c),
)
# Compare SHANK1 retention at equal receptor input with varying kinase.
# Sum ready + delayed + accessible + docked + retained for receptor balance.
start: dict[Stock, Quantity] = {ready: 0 * U, delayed: 0 * U}
