"""Optional intestinal bath. Compare PEPT1 import and downstream
alanine supply after equal dietary pulses at varying active CPO.
Four residues enter, three remain together and one glutamate is freed.
Treat the common outside pool as lumen only in this scenario.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l11_eaat2 import outside as glutamate
from runs.contributions.l11_pept1 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcidicTailRemoval(Component):
    source = (
        "Q8IVL8, R-HSA-189421, PMID 21921028, apical zinc-dependent "
        "CPO with acidic terminal preference. Assume a dietary subset "
        "leaving exactly the neutral PEPT1 cargo, no secondary clipping, "
        "buffered water. The 325 and 284 uM Km at pH 7.5 describe "
        "synthetic furylacryloyl substrates. Assume a 1 U midpoint and "
        "2/T turnover to match PEPT1 entry at unit carrier and acid."
    )
    enzyme: Stock = reads_amount(U)
    dietary: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    digest = cycle(
        rate=turnover * enzyme * dietary / (half + dietary),
        per_cycle=[move(1, dietary, peptide), form(1, glu)], publish_extent=True,
    )


active = cell.stock(cytosol, "apical_gpi_cpo", U)
cargo = cell.stock(cytosol, "luminal_glutamate_terminated_tetrapeptide", U)
parts: tuple[Component, ...] = (
    AcidicTailRemoval(enzyme=active, dietary=cargo, peptide=outside, glu=glutamate),
    synthesis(active, 0 * U / T, source="Optional mature apical enzyme delivery."),
    degradation(active, 0.05 / T, source="Borrow PEPT1 illustrative residence of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, cargo: 0 * U}
