"""R-HSA-532678. Couple MOGS availability on CDH1 and OST loop cargo.

Q13724, PMIDs 12145188 and 10788335. Remove only the outermost
alpha1,2 glucose in the lumen. Resolve reversible MOGS occupancy
by the loop cohort. Other first-cut clients read the same free
enzyme instead of drawing on an independent maximum rate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_loop_ganab import g2
from runs.contributions.l06_mogs import active
from runs.contributions.l06_osta import modified
from runs.contributions.l10_adpgk import glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LoopGlucosidaseOne(Component):
    source = (
        "Retain CDH1 illustrative 1 U apparent Km and 1/T turnover "
        "by choosing 2/(U T) capture and 1/T unproductive release. "
        "Allow unit capture and free turnover under 3/T access. "
        "Assume the ER membrane enzyme is protected while occupied. "
        "Water buffered. PMID 29449567 hepatocyte hours lack T mapping."
    )
    free: Stock = reads_amount(U)
    g3: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    g2: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    held_access = share(held, capacity=limit * held, grant=proportional)
    bind = cycle(rate=capture * free * g3, per_cycle=[move(1, g3, held), spend(1, free)])
    return_loop = cycle(rate=release * held, per_cycle=[move(1, held, g3), form(1, free)])
    cut = cycle(rate=turnover * held,
                per_cycle=[move(1, held, g2), form(1, free), form(1, glucose)], publish_extent=True)


held = cell.stock(cytosol, "er_loop_g3_mogs", U)
route = LoopGlucosidaseOne(free=active, g3=modified, held=held, g2=g2, glucose=glucose)
parts: tuple[Component, ...] = (route,)
# Compare G2 delivery to malectin and CDH1 first-cut extent at matched
# free MOGS and increasing loop input. Held contributes one MOGS and
# three pending glucoses. The initial glycan donor is already spent.
start: dict[Stock, Quantity] = {held: 0 * U}
