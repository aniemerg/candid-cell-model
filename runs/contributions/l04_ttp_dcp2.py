"""R-HSA-450431 and PMIDs 15687258, 17133347 support recruitment of
decapping machinery and XRN1 by TTP complexes. Allow direct decapping
as an alternative to PARN recruitment on unphosphorylated TTP. Assume
prior tail loss is dispensable in this branch and carry the tail within
the RNA body equivalent as for BRF1. No separate AMP release. Compare
DCP1A availability and ALDH2 body clearance at matched FOS with and
without TTP. Count docked as one each of TTP, DCP1A and intact FOS.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_brf1_decay as brf, l04_dcp2 as decap, l04_ttp_mk2 as ttp
from runs.contributions.l09_turnover import Access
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
    # PMID 17923697, conserved EDC3-DCP1 interaction. Human
    # ARE decay context doi:10.1186/s12920-018-0358-6. Assume an
    # EDC3 unit can join docked FOS before cap removal. No direct
    # RNA recognition inferred. Compare XRN1 substrate and free
    # DCP1A at matched TTP and different EDC3 availability.
    # Assume 1 T unit binding and twofold faster DCP2 access,
    # with one DCP1A, TTP, EDC3 and message in assisted.
    edc3: Stock = reads_amount(U)
    assisted: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    enhancement = parameter(2, nonnegative=True)
    join = cycle(rate=association * complexed * edc3,
                 per_cycle=[move(1, complexed, assisted), spend(1, edc3)])
    assisted_cut = cycle(
        rate=enhancement * decap.decapping.activity * assisted * enzyme,
        per_cycle=[move(1, assisted, body), form(1, edc3), form(1, released),
                   form(1, adaptor), form(1, cap)], publish_extent=True,
    )
    cleave = cycle(
        rate=decap.decapping.activity * complexed * enzyme,
        per_cycle=[spend(1, complexed), form(1, released), form(1, adaptor),
                   form(1, body), form(1, cap)],
        publish_extent=True,
    )


edc3 = cell.stock(cytosol, "available_edc3", U)
assisted = cell.stock(cytosol, "edc3_dcp1a_zfp36_fos", U)
docked = cell.stock(cytosol, "dcp1a_zfp36_fos", U)
parts: tuple[Component, ...] = (
    Access(pool=docked).named("dcp1a_ttp_fos_access"),
    # The FOS route here and the OTUD6B message route of l09_otud6b_ttp
    # both draw on free EDC3. One policy, in its owner's file.
    Access(pool=edc3).named("available_edc3_access"),
    TtpDecapping(edc3=edc3, assisted=assisted, substrate=ttp.bound, adaptor=brf.bridge.dcp1a, complexed=docked,
                 enzyme=decap.dcp2, body=decap.are_body, cap=decap.cap, released=ttp.free),
)
start: dict[Stock, Quantity] = {docked: 0 * U, edc3: 0 * U, assisted: 0 * U}

