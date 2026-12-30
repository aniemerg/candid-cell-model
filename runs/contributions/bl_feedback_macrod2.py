"""Reversible product binding withholds one MACROD2 site and one ADP-ribose.

A1Z1Q3, PMID 23474712.
Assume rapid exchange through nuclear pores as for the product of
O-acetyl-ADP-ribose hydrolysis. Use only free ADP-ribose. Neither the
protein-linked ester nor a free NAD molecule enters this complex.
One site held by product is unavailable for the Asp and Glu esters
and for the soluble substrates sharing MACROD2. Treat this transfer
of product inhibition across substrates as an assumption. ADPRM
can consume the released product.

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
from runs.contributions.l05_adprm import adpr as feedback_ligand
from runs.contributions.l10_macrod2 import active as feedback_enzyme
from runs.nuclear_inventory import cell, nucleus


class ADPRProductBinding(Component):
    source = (
        "A1Z1Q3, PMID 23474712. "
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


held = cell.stock(nucleus, "macrod2_bound_free_adp_ribose", U)
parts: tuple[Component, ...] = (
    ADPRProductBinding(
        enzyme=feedback_enzyme, ligand=feedback_ligand, held=held,
    ).named("bl_feedback_macrod2"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
