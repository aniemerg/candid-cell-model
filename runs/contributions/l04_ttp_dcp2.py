"""R-HSA-450431 and PMIDs 15687258, 17133347 support recruitment of
decapping machinery and XRN1 by TTP complexes. Allow direct decapping
as an alternative to PARN recruitment on unphosphorylated TTP. Assume
prior tail loss is dispensable in this branch and carry the tail within
the RNA body equivalent as for BRF1. No separate AMP release. Compare
DCP1A availability and ALDH2 body clearance at matched FOS with and
without TTP. Count docked as one each of TTP, DCP1A and intact FOS.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, reads_amount, spend
from runs.contributions import l04_brf1_decay as brf, l04_dcp2 as decap, l04_ttp_mk2 as ttp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TtpDecapping(Component):
    source = "Borrow BRF1 capture and DCP2 hydrolysis at 1/T each at unit partners, water buffered."
    substrate: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    recruit = cycle(
        rate=brf.handoff.binding * substrate * adaptor,
        per_cycle=[spend(1, substrate), spend(1, adaptor), form(1, complexed)],
    )
    cleave = cycle(
        rate=decap.decapping.activity * complexed * enzyme,
        per_cycle=[spend(1, complexed), form(1, released), form(1, adaptor),
                   form(1, body), form(1, cap)],
        publish_extent=True,
    )


docked = cell.stock(cytosol, "dcp1a_zfp36_fos", U)
parts: tuple[Component, ...] = (
    TtpDecapping(substrate=ttp.bound, adaptor=brf.bridge.dcp1a, complexed=docked,
                 enzyme=decap.dcp2, body=decap.are_body, cap=decap.cap, released=ttp.free),
)
start: dict[Stock, Quantity] = {docked: 0 * U}
