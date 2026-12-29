"""Q01718. At equal ACTH and assembled Gs vary ARRB2 supply
and compare adrenal exchange with ADRB2 uptake. Each selected,
captured or entered unit holds one ACTH, receptor, MRAP1 site and
arrestin. Only captured holds a neck. Retain internal hormone when
recycling the receptor and escort, before any hormone degradation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_adrb2_arrb as coat
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_mrap import occupied, surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdrenalEntry(Component):
    source = (
        "PMID 16497811 human MC2R and beta-arrestin-2 redistribution, "
        "PMC5417178 HEK cells support arrestin, clathrin and dynamin "
        "dependence. Assume occupied receptor accessible to ARRB2 "
        "at beta2 encounter scale without resolving kinase steps. "
        "Treat capture as loss of Gs access. Select recycling cohort "
        "only, lump sorting and return at 0.4/T as for CRHR2."
    )
    receptor: Stock = reads_amount(U)
    arrestin: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    return_rate = parameter(0.4 / T, nonnegative=True)
    bind = cycle(rate=association * receptor * arrestin,
                 per_cycle=[move(1, receptor, selected), spend(1, arrestin)])
    recycle = cycle(rate=return_rate * internal,
                    per_cycle=[move(1, internal, surface), form(1, arrestin), form(1, deposited)],
                    publish_extent=True)


selected, captured, entered, deposited = states = tuple(cell.stock(cytosol, name, U) for name in (
    "acth_mc2r_mrap1_arrb2", "acth_mc2r_mrap1_arrb2_neck",
    "internal_acth_mc2r_mrap1_arrb2", "deposited_acth",
))
parts: tuple[Component, ...] = (
    Access(pool=occupied).named("acth_mc2r_mrap1_access"),
    AdrenalEntry(receptor=occupied, arrestin=coat.arrestin, selected=selected,
                 internal=entered, surface=surface, deposited=deposited),
    coat.ArrestinSelection(
        epsin1=coat.epn1, inhibited=coat.occupied, surface=selected, pit=coat.neck,
        captured=captured, internal=entered, membrane=coat.bud, patch=coat.coated,
        epsin=coat.membrane, coat=coat.lattice, adaptor=coat.amph, team=coat.dynamin,
        donor=coat.gtp, released=coat.gdp, pi=coat.phosphate_c,
    ).named("mc2r_arrb2_entry"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
