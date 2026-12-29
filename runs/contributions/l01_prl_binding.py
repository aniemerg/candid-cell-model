"""Soluble prolactin receptor ectodomain buffers the PRL pulse.

P16471. PMID 11337493 reports human serum and milk PRL-binding
protein recognized by PRLR ectodomain antibodies. Use a distinct
soluble receptor supply without assigning a unique splice or shedding
origin. Resolve the first high-affinity contact only (PMID 15504038),
assuming no mixed soluble-surface complexes during this comparison.

At matched PRL compare l12_prl.ready and ZnT2 redistribution across
added soluble receptor amounts. Count each soluble complex as one PRL
and one extracellular binding protein. Membrane receptor total stays
separate. No ligand loss or coated-pit use by the soluble complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_prl import offered
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SolublePRLR(Component):
    source = (
        "Borrow the surface model first binding and release rates of "
        "1/(U T) and 0.5/T to isolate finite supply. Assume 3/T "
        "ligand access as for the surface receptor."
    )
    hormone: Stock = reads_amount(U)
    ectodomain: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(hormone, capacity=limit * hormone, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * hormone * ectodomain,
                 per_cycle=[move(1, hormone, bound), spend(1, ectodomain)], publish_extent=True)
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, hormone), form(1, ectodomain)])


soluble = cell.stock(cytosol, "outside_prlr_ectodomain", U)
bound = cell.stock(cytosol, "outside_soluble_prlr_prl", U)
parts: tuple[Component, ...] = (SolublePRLR(hormone=offered, ectodomain=soluble, bound=bound),)
start: dict[Stock, Quantity] = {soluble: 0 * U, bound: 0 * U}
