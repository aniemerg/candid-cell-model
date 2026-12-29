"""Compare GBF1 capture and ARF1 exchange as free TBC1D20 rises.
Count one RAB1B-GTP and one GAP per complex. Release phosphate at
hydrolysis and leave GDP on RAB1B for existing TRAPPII turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rab1b import rab, inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RabOneHydrolysis(Component):
    source = (
        "Q96BZ9 PMID 17684057 early secretory Rab regulation. PMID "
        "23236136 human Rab1B-TBC1D20 FTIR, rapid rearrangement then "
        "limiting bond breakage without accumulated bound phosphate. "
        "Assume ER-facing GAP has access to free early Golgi RAB1B "
        "only, excluding the separate autophagosomal Rab2A pool. "
        "Use 2/(U T) capture and 1/T committed chemistry to exceed "
        "the 0.2/T background hazard at 1 U GAP. Buffer water and Mg."
    )
    enzyme: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=association * enzyme * switch,
                    per_cycle=[move(1, switch, complexed), spend(1, enzyme)])
    reset = cycle(rate=turnover * complexed,
                  per_cycle=[move(1, complexed, inactive), form(1, enzyme), form(1, phosphate)],
                  publish_extent=True)


enzyme = cell.stock(cytosol, "er_available_tbc1d20", U)
held = cell.stock(cytosol, "early_rab1b_gtp_tbc1d20", U)
parts: tuple[Component, ...] = (
    Access(pool=enzyme).named("tbc1d20_engagement_or_loss"),
    RabOneHydrolysis(enzyme=enzyme, switch=rab, complexed=held, inactive=inactive, phosphate=phosphate_c),
    synthesis(enzyme, 0 * U / T, source="Conditional ER GAP input."),
    degradation(enzyme, 0.1 / T, source="Borrow GBF1 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, held: 0 * U}
