"""R-HSA-5668947. PMID 23161543, primary human intestinal smooth
muscle under physiological cyclic stretch. Represent the positive
PAK1 contribution to inhibitory MYPT1 marking only in that regime.
Compare myosin light-chain reset and MPRIP capture at matched ROCK2
and available PP1. Count one PP1 and one MYPT1 per inhibited unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_bmp_pak import pak, on, atp_c, adp_c
from runs.contributions.l02_mypt1 import active
from runs.contributions.l12_rock2 import inhibited


class PakMyptMark(Component):
    source = (
        "Use shared Thr696 as an inhibitory equivalent, without claiming "
        "direct site specificity from stretch data. Assume permissive "
        "lipids, CDC42 half-response 1 U as for shootin and effective "
        "transfer at 1/T with unit active PAK1 and ATP. Reuse ROCK2 "
        "module recovery for the common mark. Omit other PAK outputs."
    )
    kinase: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    inhibit = cycle(rate=activity * kinase * switch / (1 * U + switch) * phosphatase * donor,
                    per_cycle=[move(1, phosphatase, marked), move(1, donor, spent)],
                    publish_extent=True)


parts: tuple[Component, ...] = (
    PakMyptMark(kinase=pak, switch=on, phosphatase=active, marked=inhibited,
                donor=atp_c, spent=adp_c),
)
start: dict[Stock, Quantity] = {}
