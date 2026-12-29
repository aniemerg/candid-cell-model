"""Q8IWC1. PMID 30770434 measured increased kinesin-1 landing
and processivity with purified MAP7D3. Apply the landing effect
to the existing Gadkin cargo pulse as a hypothesis for full-length
motor. Leave the basal transport route and cargo identity intact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ap1ar import loaded, distal, paired, mobile, rab, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AssistedLanding(Component):
    source = (
        "Assume rapid lattice sampling with the l12_ap1ar 1 U track "
        "half scale. One MAP7D3 per landed motor. Borrow MAP7D2 "
        "1 T unit encounter and 2 T residence. Assume a landed motor "
        "steps in 0.5 T at 1 U ATP. One effective ATP per delivery, "
        "omitting distance and returning MAP7D3 after transit."
    )
    factor: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    landed: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    marker: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    step = parameter(2 / (U * T), nonnegative=True)
    land = cycle(rate=capture * factor * cargo * track / (1 * U + track),
                 per_cycle=[move(1, cargo, landed), spend(1, factor)])
    leave = cycle(rate=off * landed,
                  per_cycle=[move(1, landed, cargo), form(1, factor)])
    deliver = cycle(rate=step * landed * atp,
                    per_cycle=[move(1, landed, distal), form(1, adaptor), form(1, motor),
                               form(1, marker), form(1, factor), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


free = cell.stock(cytosol, "mobile_map7d3", U)
landed = cell.stock(cytosol, "map7d3_gadkin_kif5_cargo", U)
parts: tuple[Component, ...] = (
    AssistedLanding(factor=free, track=polymer, cargo=loaded, landed=landed, distal=distal,
                    adaptor=paired, motor=mobile, marker=rab, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=landed).named("map7d3_landing_access"),
)
# Compare combined distal delivery across MAP7D3 inputs. Landed holds
# all constituents of loaded including the same TFRC-apo equivalent.
start: dict[Stock, Quantity] = {free: 0 * U, landed: 0 * U}
