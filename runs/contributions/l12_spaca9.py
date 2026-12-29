"""PMID 36191189, human respiratory doublets by cryo-EM. SPACA9
forms lumenal striations at 8 nm spacing in the B tubule. Count
twelve stripe complements per l01_outer_doublet 96 nm segment,
leaving copies per stripe unresolved. Only the decorated fraction
uses this route. Neither obligatory incorporation nor altered dynein
activity is inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l01_outer_doublet as outer
from runs.nuclear_inventory import cell


class InnerStripes(Component):
    source = (
        "Hypothesize incorporation during B growth before external "
        "registers become available. Reserve an A segment, the same "
        "10/13 tubulin allotment and a full stripe complement. Borrow "
        "B closure rate at 12 U free stripes and 1 T maturation from "
        "CIMIP2B. Competes with direct completion for the same positions."
    )
    first: Stock = reads_amount(U)
    tubulin: Stock = reads_amount(U)
    stripes: Stock = reads_amount(U)
    forming: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    ruler: Stock = reads_amount(U)
    registers: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(first, capacity=limit * first, grant=proportional)
    coating = parameter(0.5 / (U * U * T), nonnegative=True)
    maturation = parameter(1 / T, nonnegative=True)
    stage = cycle(rate=coating * first * tubulin * stripes / 12,
                  per_cycle=[move(1, first, forming), spend(10 / 13, tubulin), spend(12, stripes)])
    close = cycle(rate=maturation * forming,
                  per_cycle=[move(1, forming, complete), form(12, retained),
                             form(1, ruler), form(4, registers)], publish_extent=True)


free = cell.stock(outer.cilium, "spaca9_stripe_equivalents", U)
forming = cell.stock(outer.cilium, "spaca9_forming_doublet", U)
retained = cell.stock(outer.cilium, "spaca9_installed_stripes", U)
parts: tuple[Component, ...] = (
    InnerStripes(first=outer.first, tubulin=outer.cargo, stripes=free, forming=forming,
                 complete=outer.complete, retained=retained, ruler=outer.slots, registers=outer.vacant),
)
# Compare timing of ruler capture at equal delivered tubulin. Count
# 23/13 tubulin per forming or complete segment. Retained tracks protein only.
start: dict[Stock, Quantity] = {free: 0 * U, forming: 0 * U, retained: 0 * U}
