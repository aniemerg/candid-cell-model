"""O60496. PMID 19786546 supports direct docking and RASA1
recruitment in human myeloid cells. Choose this context because
R-HSA-8855617 leaves RASA1 dependence of RET signaling open.
Start with phospho-CD200R and recruitment-competent phospho-DOK2,
omitting upstream phosphorylation. Neither is catalytic.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_rasa1 import active, nras, gdp, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DokTwoRecruitment(Component):
    source = (
        "DOK2 PTB to phosphoreceptor Kd about 1 micromolar at 37 C. "
        "Assume 1 micromolar/U effective local volume and 1/(U T) "
        "association. Borrow RASA1 2 T escape and 1/T hydrolysis "
        "at unit NRAS-GTP, approximating rapid local encounter."
    )
    receptor: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pair, capacity=limit * pair, grant=proportional)
    docking = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    recruit = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=docking * receptor * adapter,
                 per_cycle=[move(1, receptor, pair), spend(1, adapter)])
    detach = cycle(rate=off * pair, per_cycle=[move(1, pair, receptor), form(1, adapter)])
    load = cycle(rate=recruit * pair * gap, per_cycle=[move(1, pair, tethered), spend(1, gap)])
    unload = cycle(rate=release * tethered, per_cycle=[move(1, tethered, pair), form(1, gap)])
    reset = cycle(rate=activity * tethered * loaded,
                  per_cycle=[move(1, loaded, spent), form(1, pi)], publish_extent=True)


receptor, adapter, pair, tethered = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "surface_phospho_cd200r", "phospho_dok2", "cd200r_dok2", "cd200r_dok2_rasa1",
    )
)
parts: tuple[Component, ...] = (
    DokTwoRecruitment(receptor=receptor, adapter=adapter, pair=pair, gap=active,
                      tethered=tethered, loaded=nras, spent=gdp, pi=phosphate_c),
)
# Compare SHOC2 capture at fixed RASA1 with varying DOK2. Add
# tethered to RASA1, receptor and adapter totals. One Pi per reset.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
