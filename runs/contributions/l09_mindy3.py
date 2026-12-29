"""Q9H8M7. doi:10.1038/s44319-026-00825-1 reports distal cleavage
of K48 Ub5 by MINDY3. Select a nuclear-accessible enzyme cohort.
Compare MINDY2 first-cut extent and early ubiquitin supply for UBA6
at fixed LIN28B rescue. Count five ubiquitins per free or held
pentamer, four per tetramer and one entering the free pool per cut.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_mindy2 import penta, tetra, ubiquitin
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class MindyContact(InhibitorBinding):
    source = (
        "Assume one enzyme per K48 pentamer with 1/(U T) capture "
        "on the MINDY2 scale and spontaneous release 0.5/T. "
        "Leave RAD23 recruitment unresolved."
    )


class MindyDistalCut(Component):
    source = (
        "Assume 1/T first hydrolysis with buffered water and rapid "
        "exchange of the released monomer. Stop at the tetramer."
    )
    complexed: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    shorter: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    cut = cycle(rate=activity * complexed,
                per_cycle=[move(1, complexed, shorter), form(1, enzyme), form(1, monomer)],
                publish_extent=True)


free = cell.stock(nucleus, "nuclear_mindy3", U)
held = cell.stock(nucleus, "mindy3_k48_ub5", U)
parts: tuple[Component, ...] = (
    MindyContact(inhibitor=free, partner=penta, bound=held),
    MindyDistalCut(complexed=held, enzyme=free, shorter=tetra, monomer=ubiquitin),
    Access(pool=penta).named("nuclear_k48_ub5_access"),
    Access(pool=free).named("mindy3_access"),
    Access(pool=held).named("mindy3_ub5_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear DUB delivery."),
    degradation(free, 0.1 / T, source="Borrow MINDY2 10 T lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
