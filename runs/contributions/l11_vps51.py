"""At matched GARP and VAMP4 compare GOPC retention and AP1 reuse
as VPS51-STX6 contact varies. Count one GARP including VPS51, one
VAMP4 and STX6 in both intermediates. Only the second holds VTI1A.
Release GARP to the TGN and retain all SNAREs in the shared cis set.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_stx6 import held, membrane, six, vti, syntaxin, cis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AngDocking(Component):
    source = (
        "Q9UID3 PMID 23932592 human Ang2 contact with STX6 Habc. "
        "Assume the VPS51 site of VAMP4-bound GARP can capture free "
        "STX6 before VTI1A and STX16 engagement. Use l11_stx6 unit "
        "pairing and 2 T residence. No second fusion event on occupied "
        "carriers. NSF reset stays in l11_stx6. Hepatocyte 73600 "
        "copies/cell (PMID 35579278 EV2 Tab3 row 9929) do not specify "
        "the fraction in GARP versus EARP or a conversion to U."
    )
    carrier: Stock = reads_amount(U)
    stx6: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    vti1a: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    stx16: Stock = reads_amount(U)
    garp: Stock = reads_amount(U)
    fused: Stock = reads_amount(U)
    contact = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=contact * carrier * stx6,
                 per_cycle=[move(1, carrier, docked), spend(1, stx6)])
    leave = cycle(rate=off * docked, per_cycle=[move(1, docked, carrier), form(1, stx6)])
    prime = cycle(rate=pairing * docked * vti1a,
                  per_cycle=[move(1, docked, primed), spend(1, vti1a)])
    abort = cycle(rate=off * primed, per_cycle=[move(1, primed, docked), form(1, vti1a)])
    fuse = cycle(rate=pairing * primed * stx16,
                 per_cycle=[move(1, primed, fused), spend(1, stx16), form(1, garp)], publish_extent=True)


docked = cell.stock(cytosol, "garp_vamp4_vps51_stx6", U)
primed = cell.stock(cytosol, "garp_vamp4_vps51_stx6_vti1a", U)
parts: tuple[Component, ...] = (
    AngDocking(carrier=held, stx6=six, docked=docked, vti1a=vti, primed=primed,
               stx16=syntaxin, garp=membrane, fused=cis),
    Access(pool=vti).named("vti1a_access"),
    Access(pool=docked).named("vps51_stx6_access"),
    Access(pool=primed).named("vps51_stx6_vti1a_access"),
)
start: dict[Stock, Quantity] = {docked: 0 * U, primed: 0 * U}
