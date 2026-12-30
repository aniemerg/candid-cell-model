"""Return nuclear sirtuin products to the accessible ADP-ribose pool.

Compare ADPRM production of AMP and ribose-5-P across MACROD2 amounts
at fixed nuclear NAD supply. Count one acetate and one ADP-ribose per
hydrolysis. Add the cumulative extent to residual acetyl-ADP-ribose
when recovering total sirtuin production across the shared H4 and clock
routes. Assume fast product exchange through nuclear pores.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l05_adprm import adpr
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l07_sirt1 import acetyl_adpr
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class AcetylAdprHydrolysis(Component):
    source = (
        "A1Z1Q3 RHEA:57060. PMID 21257746 human MacroD2 in vitro "
        "O-acetyl-ADP-ribose Km 107 ± 38 micromolar, kcat 0.12/s. "
        "Use 100 micromolar/U as in l10_nmnat1. Assume 1/T turnover "
        "without calibrating T to seconds. Lump acetyl positional isomers "
        "and buffer water and protons. No protein-linked substrate here."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(rate=turnover * enzyme * substrate / (1.07 * U + substrate),
                      per_cycle=[move(1, substrate, product), form(1, acid)],
                      publish_extent=True)


active = cell.stock(nucleus, "active_macrod2", U)
reaction = AcetylAdprHydrolysis(enzyme=active, substrate=acetyl_adpr, product=adpr, acid=acetate)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Assume delivery at unit nuclear activity."),
    degradation(active, 0.05 / T, source="Assume mean lifetime of 20 T versus 1 T turnover."),
)
start: dict[Stock, Quantity] = {active: 1 * U}


# MACROD2 (UniProt A1Z1Q3, RHEA:57060) supplies the nucleus pool read by
# AcetylAdprHydrolysis.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "MACROD2", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l10_macrod2_active_access"),
)
