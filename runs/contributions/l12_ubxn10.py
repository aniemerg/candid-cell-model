"""PMID 26389662 reports UBXN10 interaction with IFT38/CLUAP1,
VCP-dependent ciliary localization and altered IFT-B stability with
loss of VCP activity. Represent stabilization as an extra productive
B1:B2 encounter at the ciliary base. Basal assembly persists.
No assignment of an extracted client or change in train velocity.

At fixed IFT38 and B1 compare CPLANE delivery and VCP available
to UFD1 across UBXN10 pulses. Each docked complex holds a B2 and
a VCP–UBXN10 unit. Completion retains B2 and B1 in one shared slot
and returns the motor and adaptor together.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, spend, form, parameter, reads_amount
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l08_iftb import b1, b2, slots
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vcp import hexamer, atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IftContact(BAF45Binding):
    source = (
        "One accessible adaptor per VCP hexamer and one IFT38 "
        "contact per B2. Assume 1/(U T) capture, 2 T residence "
        "and protection from free hexamer loss until release."
    )


class AssistedJoining(Component):
    source = (
        "Assume one ATP equivalent per successful VCP cycle as "
        "in l09_vcp. Use twice basal joining at 1 U ATP to model "
        "improved retention. No measured enhancement factor."
    )
    core: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    rate = parameter(2 / (U * U * T), nonnegative=True)
    join = cycle(rate=rate * core * docked * atp, publish_extent=True,
                 per_cycle=[move(1, docked, complete), spend(1, core), form(1, released),
                            move(1, atp, adp), form(1, pi)])


free, motor, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "basal_ubxn10", "ubxn10_vcp", "ubxn10_vcp_iftb2",
))
parts: tuple[Component, ...] = (
    IftContact(scaffold=hexamer, partner=free, assembled=motor).named("vcp_ubxn10"),
    IftContact(scaffold=motor, partner=b2, assembled=held).named("ubxn10_ift38"),
    AssistedJoining(core=b1, docked=held, released=motor, complete=slots,
                    atp=atp_c, adp=adp_c, pi=phosphate_c).named("ubxn10_assistedjoining"),
    Access(pool=motor).named("vcp_ubxn10_access"),
    Access(pool=held).named("ubxn10_ift38_access"),
    Access(pool=b1).named("basal_ift_b1_access"),
    Access(pool=b2).named("basal_ift_b2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
