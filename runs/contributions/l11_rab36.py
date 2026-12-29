"""Return peripheral pigment cargo to the Rab27A–MLPH capture pool.

Compare repeated MYO5A demand and Rab7-dependent loading at equal
dynein supply. Count engaged cargo once each for pigment, Rab36-GTP,
RILP, dynein and dynactin. Free active Rab can hydrolyze independently.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_mlph import peripheral
from runs.contributions.l08_bloc3 import delivered, melanosome
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dynactin import dynein, dynactin
from runs.contributions.l12_rilp import scaffold
from runs.nuclear_inventory import cell


class PigmentReturn(Component):
    source = (
        "O95755 RHEA:19669 PMC3436592 Rab36-RILP retrograde transport "
        "in mouse melanocytes. Transfer to a human pigment pulse. Use "
        "shared available RILP with ORP1L as passenger, abundant tracks. "
        "Assume stable Rab total, effective 1/T exchange at unit GTP, "
        "0.1/T reset as for Rab27B. Borrow RILP 0.5/T loading at unit "
        "partners and MLPH 2/T access, 0.5/T escape and one lumped ATP "
        "step at unit inputs. Water buffered."
    )
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    rilp: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    rab_access = share(on, capacity=limit * on, grant=proportional)
    exits = share(bound, capacity=limit * bound, grant=proportional)
    exchange = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(0.1 / T, nonnegative=True)
    load = parameter(0.5 / (U * U * U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(rate=exchange * off * donor,
                     per_cycle=[move(1, off, on), move(1, donor, displaced)])
    hydrolyze = cycle(rate=reset * on, per_cycle=[move(1, on, off), form(1, pi)])
    recruit = cycle(rate=load * outer * on * rilp * motor * adaptor,
                    per_cycle=[move(1, outer, bound), spend(1, on), spend(1, rilp),
                               spend(1, motor), spend(1, adaptor)])
    detach = cycle(rate=escape * bound,
                   per_cycle=[move(1, bound, outer), form(1, on), form(1, rilp),
                              form(1, motor), form(1, adaptor)])
    arrive = cycle(rate=travel * bound * atp,
                   per_cycle=[move(1, bound, inner), form(1, on), form(1, rilp), form(1, motor),
                              form(1, adaptor), move(1, atp, adp), form(1, pi)], publish_extent=True)


inactive, active, engaged = (
    cell.stock(melanosome, name, U) for name in ("rab36_gdp", "rab36_gtp", "rab36_rilp_motor_pigment")
)
parts: tuple[Component, ...] = (
    PigmentReturn(off=inactive, on=active, donor=gtp, displaced=gdp, outer=peripheral,
                  inner=delivered, bound=engaged, rilp=scaffold, motor=dynein, adaptor=dynactin,
                  atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {inactive: 0 * U, active: 0 * U, engaged: 0 * U}
