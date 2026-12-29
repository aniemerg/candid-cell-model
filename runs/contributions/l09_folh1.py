"""Neural boundary scenario with FOLH1 exposed to extracellular NAAG.

Q04609 row 368829 IDA and UniProt Q04609 catalytic activity support
N-acetylaspartylglutamate hydrolysis. Use the outside-pool convention
of l06_gluk. These stocks do not mix with metabolic cytosolic glutamate.
Exposure to a common extracellular pool does not imply endogenous
coexpression of receptor and hydrolase in a particular cell type.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_gluk import glutamate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class NaagHydrolysis(Component):
    source = (
        "Human GCPII doi:10.1111/j.1432-1033.2004.04209.x. Count folded "
        "active membrane enzyme with required metals already present. "
        "Assume saturable cleavage, 1 U half-load matching the GluK ligand "
        "scale and 1/T turnover slower than receptor relaxation. No "
        "conversion from in vitro concentration to extracellular amount."
    )
    enzyme: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    naa: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.0001, 10000))
    turnover = parameter(1 / T, nonnegative=True)
    split = cycle(rate=turnover * enzyme * peptide / (peptide + half),
                  per_cycle=[spend(1, peptide), form(1, naa), form(1, ligand)],
                  publish_extent=True)


enzyme = cell.stock(cytosol, "surface_folh1", U)
peptide = cell.stock(cytosol, "naag_outside", U)
naa = cell.stock(cytosol, "n_acetylaspartate_outside", U)
hydrolysis = NaagHydrolysis(enzyme=enzyme, peptide=peptide, naa=naa, ligand=glutamate)
parts: tuple[Component, ...] = (
    hydrolysis,
    synthesis(enzyme, 0 * U / T, source="Neural interface supplied only for a selected pulse."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T surface residence before loss."),
)
# With GluK subunits present compare sodium entry at equal positive
# NAAG with or without enzyme. Peptide + NAA preserves the aspartyl unit.
start: dict[Stock, Quantity] = {enzyme: 0 * U, peptide: 0 * U, naa: 0 * U}
