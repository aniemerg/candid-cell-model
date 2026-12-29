"""Reactome R-HSA-9969493. doi:10.1371/journal.pone.0173543 Fig 2,
ITC with full-length HSP90 beta and soluble FKBP8 constructs: two
FKBP8 per dimer. Borrow the site count for HSP90AA1. Assume equivalent
independent sites and expose only fully loaded dimers to DNAAF11.
This replaces the prior one-FKBP8 effective complex.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_fbxl6 import client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DimerLoading(Component):
    source = (
        "Assume 0.125 U/T dimerization at 0.5 U free monomer. Per-site "
        "binding takes 1 T at 1 U FKBP8 and residence 2 T. Weight hazards "
        "by site multiplicity. Proportionally share up to three pool "
        "turnovers per T. Dissociation to monomers requires an empty dimer."
    )
    monomer: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    binding = share(ligand, capacity=limit * ligand, grant=proportional)
    vacant = share(empty, capacity=limit * empty, grant=proportional)
    partial = share(single, capacity=limit * single, grant=proportional)
    complete = share(double, capacity=limit * double, grant=proportional)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    split = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=pairing * monomer * monomer, per_cycle=[spend(2, monomer), form(1, empty)])
    separate = cycle(rate=split * empty, per_cycle=[spend(1, empty), form(2, monomer)])
    first = cycle(rate=2 * capture * ligand * empty, per_cycle=[spend(1, ligand), move(1, empty, single)])
    second = cycle(rate=capture * ligand * single, per_cycle=[spend(1, ligand), move(1, single, double)])
    lose_one = cycle(rate=2 * release * double, per_cycle=[form(1, ligand), move(1, double, single)])
    lose_last = cycle(rate=release * single, per_cycle=[form(1, ligand), move(1, single, empty)])


fkbp8 = cell.stock(cytosol, "available_fkbp8", U)
empty = cell.stock(cytosol, "hsp90aa1_dimer", U)
single = cell.stock(cytosol, "hsp90_dimer_one_fkbp8", U)
loaded = cell.stock(cytosol, "hsp90_dimer_fkbp8", U)
loading = DimerLoading(monomer=client, ligand=fkbp8, empty=empty, single=single, double=loaded)
parts: tuple[Component, ...] = (loading,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (fkbp8, empty, single, loaded)}
