"""Q14203. PMID 19619496 reports SNX5/6 interaction with p150Glued
and dynein-dependent endosome-to-TGN transport. Use an optional
SNX6-positive subset of the l11_vps26b generic endosomal cargo pulse.
This co-residence is assumed. Do not assign CI-MPR to VPS26B.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dynactin import dynein, dynactin, atp_c, adp_c
from runs.contributions.l11_vps26b import held, free, mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomeReturn(Component):
    source = (
        "One SNX6 sorting unit and one dynein-dynactin per productive "
        "carrier. DCTN1 remains within dynactin. Assume other activating "
        "factors permissive. Match VPS26B release at unit SNX6 with "
        "1 T motor loading and a single ATP budget per trip. Borrow "
        "1 U lattice midpoint. Release all partners before SNARE fusion."
    )
    selected: Stock = reads_amount(U)
    nexin: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    traveling: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    package = cycle(rate=capture * selected * nexin,
                    per_cycle=[move(1, selected, carrier), spend(1, nexin)])
    abort = cycle(rate=off * carrier,
                  per_cycle=[move(1, carrier, selected), form(1, nexin)])
    load = cycle(rate=assembly * carrier * motor * scaffold,
                 per_cycle=[move(1, carrier, traveling), spend(1, motor), spend(1, scaffold)])
    deliver = cycle(rate=transit * traveling * atp * lattice / (1 * U + lattice),
                    per_cycle=[move(1, traveling, ready), form(1, nexin), form(1, motor),
                               form(1, scaffold), form(1, coat), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


nexin, carrier, traveling = (
    cell.stock(cytosol, name, U) for name in (
        "endosomal_snx6_units", "snx6_vps26b_cargo", "snx6_vps26b_dynein_dynactin",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=held).named("vps26b_retrieval_access"),
    Access(pool=carrier).named("snx6_carrier_access"),
    EndosomeReturn(selected=held, nexin=nexin, carrier=carrier, motor=dynein,
                   scaffold=dynactin, traveling=traveling, lattice=polymer, coat=free,
                   ready=mobile, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
# At fixed SNX6 compare TGN arrival and BICD2 capture across DCTN1
# supply. Both states hold cargo, SNX6 and VPS26B. Traveling holds
# two DCTN1 within one intact dynactin.
start: dict[Stock, Quantity] = {nexin: 0 * U, carrier: 0 * U, traveling: 0 * U}
