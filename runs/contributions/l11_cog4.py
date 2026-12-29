"""Compare available BET1L for AP5 retrieval and COG fusion.

Vary Rab6A at matched retrograde carrier input. Count each reserved
state as one COG, one GTP-Rab6A and one ready SNARE set. Completion
returns COG and Rab6A while the consumed set becomes cis and must
pass through NSF before its BET1L can redistribute.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_cog import ready, mobile, delivered, cis, cog
from runs.contributions.l11_cog6 import bound
from runs.contributions.l11_ric1 import mobile as rab
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CogReservation(Component):
    source = (
        "R-HSA-6811433 PMID 18086915 COG4 interaction with Syntaxin5a "
        "supports SNARE stabilization. Assume STX5 binding can coexist "
        "with Rab6A on COG6. Reserve one compatible STX5, GOSR1, "
        "palmitoylated YKT6 and BET1L capacity set before carrier "
        "arrival, without requiring direct contact with every chain. "
        "Lump capture and fusion at COG 1 T unit capture. Assume 2 T "
        "reservation, 1 T binding and two pools/T access. Use existing "
        "complex counts, as total hepatocyte protein measurements omit "
        "the compatible fraction."
    )
    tether: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    reserved: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    cog: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    exits = share(reserved, capacity=limit * reserved, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    reserve = cycle(rate=binding * tether * ready,
                    per_cycle=[move(1, tether, reserved), spend(1, ready)])
    leave = cycle(rate=release * reserved,
                  per_cycle=[move(1, reserved, tether), form(1, ready)])
    fuse = cycle(rate=transit * reserved * mobile,
                 per_cycle=[move(1, reserved, cis), move(1, mobile, delivered),
                            form(1, cog), form(1, rab)], publish_extent=True)


reserved = cell.stock(cytosol, "cog_rab6a_stx5_reserved_set", U)
parts: tuple[Component, ...] = (
    CogReservation(tether=bound, ready=ready, reserved=reserved, mobile=mobile,
                   delivered=delivered, cis=cis, cog=cog, rab=rab),
)
start: dict[Stock, Quantity] = {reserved: 0 * U}
