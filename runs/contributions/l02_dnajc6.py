"""PMID 12791276 links auxilin interaction with dynamin to
coated vesicle formation. Select an early DNAJC6 recruitment
branch on the l11_dnm1 neuronal endophilin pit. Retain late
recruitment after ordinary scission. Assume early auxilin remains
on the detached coat for the same HSPA8-dependent uncoating cycle.

At fixed pit input compare late recruitment and clathrin recovery
as DNAJC6 varies. Count both necks in pit, clathrin, endophilin,
DNM1 and GTP totals. Only the second also holds one auxilin.
Existing allocations cover the free participants.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_dnm1 import active, occupied, pair, primed, auxilin, gtp, gdp, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EarlyAuxilin(Component):
    source = (
        "Use one representative GTP per DNM1 team as for late loading. "
        "Assume equal unit encounter rates, 2 T empty-neck residence "
        "and 1 T committed scission. No pre-scission ATP hydrolysis."
    )
    motor: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    neck: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=capture * motor * pit * donor,
                     per_cycle=[move(1, pit, neck), spend(1, motor), spend(1, donor)])
    abort = cycle(rate=escape * neck,
                  per_cycle=[move(1, neck, pit), form(1, motor), form(1, donor)])
    recruit = cycle(rate=binding * neck * factor,
                    per_cycle=[move(1, neck, ready), spend(1, factor)])
    detach = cycle(rate=turnover * ready,
                   per_cycle=[move(1, ready, coat), form(1, motor), form(1, released),
                              form(1, spent), form(1, pi)], publish_extent=True)


neck = cell.stock(cytosol, "endophilin_pit_dnm1_gtp", U)
ready = cell.stock(cytosol, "endophilin_pit_dnm1_gtp_dnajc6", U)
parts: tuple[Component, ...] = (
    Access(pool=neck).named("dnm1_early_neck_access"),
    EarlyAuxilin(motor=active, pit=occupied, neck=neck, factor=auxilin, ready=ready,
                 released=pair, coat=primed, donor=gtp, spent=gdp, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {neck: 0 * U, ready: 0 * U}
