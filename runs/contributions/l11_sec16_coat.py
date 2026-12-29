"""Compare apoB loading and BET1 availability across SEC16A inputs
at fixed free SEC23A, SEC24D and SAR1B-GTP. Each intermediate holds
one inner coat and one GTP. Docked holds one SEC16A-SEC13 set.
Departed carrier holds Q set and coat slot instead. One phosphate
returns on uncoating.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_sar1b as sar, l11_sec24d as cargo
from runs.contributions.l08_sec16b import occupied
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ulk_sec23a import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ExitSiteContact(Component):
    source = (
        "R-HSA-5694417 PMIDs 22675024, 17005010 SEC16 localization "
        "of nascent COPII. Choose one active SAR1B, SEC23A and SEC24D "
        "per inner unit, one SEC16A-SEC13 allotment as scaffold proxy, "
        "TFG permissive. PMIDs 18843296, 27413010 support the Q set "
        "as a compatible C/D client. Assume reversible recruitment "
        "at SEC16 unit encounter and 1 T dwell, using generic coat "
        "slot for remaining capacity. Release scaffold upon budding. "
        "Borrow SEC24D packaging and GAP-assisted uncoating scales, "
        "water buffered. No extra nucleotide exchange beyond SEC12."
    )
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    sec23: Stock = reads_amount(U)
    sec24: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    packaging = parameter(0.9 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1.6 / T, nonnegative=True)
    assemble = cycle(rate=association * active * sec23 * sec24,
                     per_cycle=[move(1, active, inner), spend(1, sec23), spend(1, sec24)])
    split = cycle(rate=escape * inner,
                  per_cycle=[move(1, inner, active), form(1, sec23), form(1, sec24)])
    dock = cycle(rate=binding * inner * scaffold,
                 per_cycle=[move(1, inner, docked), spend(1, scaffold)], publish_extent=True)
    leave = cycle(rate=escape * docked, per_cycle=[move(1, docked, inner), form(1, scaffold)])
    bud = cycle(rate=packaging * docked * cargo * coat,
                per_cycle=[move(1, docked, carrier), spend(1, cargo), spend(1, coat), form(1, scaffold)])
    release = cycle(rate=hydrolysis * carrier,
                    per_cycle=[move(1, carrier, released), form(1, coat), form(1, resting),
                               form(1, sec23), form(1, sec24), form(1, pi)], publish_extent=True)


inner, docked, carrier = states = tuple(cell.stock(cytosol, name, U) for name in (
    "sar1b_gtp_sec23a_sec24d", "sec16a_sec13_sar1b_gtp_sec23a_sec24d", "sar1b_sec23a_sec24d_copii_qset",
))
parts: tuple[Component, ...] = (
    ExitSiteContact(active=sar.active, resting=sar.resting, sec23=free, sec24=cargo.adaptor,
                    scaffold=occupied, inner=inner, docked=docked, cargo=cargo.er, coat=cargo.free,
                    carrier=carrier, released=cargo.q, pi=sar.phosphate_c),
    *(Access(pool=s).named("sec16_contact_" + label) for s, label in (
        (occupied, "scaffold"), (cargo.adaptor, "sec24d"), (inner, "inner"), (docked, "docked"))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
