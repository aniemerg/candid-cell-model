"""Reversible calcium occupancy limits free PSPH catalytic sites.

P78330, PMID 15291819.
One mature PSPH unit counts an assembled chain equivalent. Model one
inactive site per bound calcium with magnesium buffered. Reversible
occupancy is a hypothesis for the reported inhibition. The calcium
stock counts exchangeable ions, with no free-ion calibration.
Only free sites process L-phosphoserine or capture its D isomer.
Extrapolation to D-substrate binding is assumed. Calcium does not
directly modify amino acid activation by seryl-tRNA synthetase.

Assume one reversible inhibitory complex with an effective midpoint
of 1 U and release at 2/T. Divide release by midpoint to set
association in 1/(U T). No measured microscopic rate is inferred.
Keep both ligand and enzyme in the bound pool. Existing protein
supply and free loss remain with their original owners. Assume the
occupied site is protected during its short residence. This can
change the distribution between free and occupied sites. Initially
no sites are assigned to this complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium as feedback_ligand
from runs.contributions.l10_psph import psph as feedback_enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CalciumSiteBinding(Component):
    source = (
        "P78330, PMID 15291819. "
        "Reversible occupancy is assumed. Count one inhibitor and "
        "one available catalytic site per complex."
    )
    enzyme: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    midpoint = parameter(1 * U, within=(0.0001, 1000))
    release = parameter(2 / T, nonnegative=True)
    bind = cycle(
        rate=release / midpoint * enzyme * ligand,
        per_cycle=[move(1, enzyme, held), spend(1, ligand)],
        publish_extent=True,
    )
    return_free = cycle(
        rate=release * held,
        per_cycle=[move(1, held, enzyme), form(1, ligand)],
        publish_extent=True,
    )


held = cell.stock(cytosol, "psph_calcium_occupied_site", U)
parts: tuple[Component, ...] = (
    CalciumSiteBinding(
        enzyme=feedback_enzyme, ligand=feedback_ligand, held=held,
    ).named("bl_feedback_psph"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
