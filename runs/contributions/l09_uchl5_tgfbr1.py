"""R-HSA-2179293 and R-HSA-2179291. PMID 16027725 used mouse
Uchl5 and Smad7 with human receptor, PMID 22344298 human USP15.
Preserve SMAD7 modification for both routes, as observed for USP15
and unresolved for UCHL5. Each bound complex retains two Ub, each
cleaved complex one. Compare receptor availability and ADRM1 or
TIFAB recruitment at matched dual input. Use existing enzymes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_smurf1_smad7 import dual
from runs.contributions.l09_tifab import usp15
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uchl5 import free, ubiquitin
from runs.contributions.l10_tgfbr1 import active
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReceptorDUBContact(InhibitorBinding):
    source = "Assume one enzyme per SMAD7 at 1/(U T) and escape at 0.5/T as for TIFAB."


class ReceptorDUBCut(Component):
    source = (
        "Borrow 1/T hydrolysis from R-SMAD rescue, buffered water. "
        "Release one Ub and enzyme immediately. Retain receptor "
        "phosphates, SMAD7, ligand and TGFBR2."
    )
    held: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    cleave = cycle(rate=turnover * held,
                   per_cycle=[move(1, held, cleared), form(1, enzyme), form(1, ub)],
                   publish_extent=True)


cleared = cell.stock(cytosol, "ub_smad7_cleared_tgfbr1", U)
released = cell.stock(cytosol, "single_ub_smad7", U)
parts: tuple[Component, ...] = (
    Access(pool=dual).named("dual_smad7_tgfbr1_access"),
    # Hypothesize modified SMAD7 retains the original reversible
    # inhibition kinetics after cleavage. Keep apart from K48 sets.
    InhibitorBinding(inhibitor=released, partner=active, bound=cleared).named("ub_smad7_tgfbr1"),
)
start: dict[Stock, Quantity] = {cleared: 0 * U, released: 0 * U}
for label, enzyme in (("uchl5", free), ("usp15", usp15)):
    held = cell.stock(cytosol, label + "_dual_smad7_tgfbr1", U)
    parts += (
        ReceptorDUBContact(inhibitor=enzyme, partner=dual, bound=held).named(label + "_dock_tgfbr1"),
        ReceptorDUBCut(held=held, cleared=cleared, enzyme=enzyme,
                       ub=ubiquitin).named(label + "_clear_tgfbr1"),
        Access(pool=held).named(label + "_tgfbr1_access"),
    )
    start[held] = 0 * U
