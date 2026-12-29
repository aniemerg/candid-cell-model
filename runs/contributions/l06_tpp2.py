"""One accessible tripeptide per IRP2 proteasomal product bundle.

P29144, PMID 25525876 amino acid homeostasis and PMID 22483107 human
TPPII cryo-EM. Count assembled cytosolic spindle activity equivalents,
with dimer assembly implicit. Resolve one N-terminal cut on one long
fragment in the bundle. Shortened bundle retains all other fragments.
Use a tracer composition of one Ala plus two other residues, as in
l11_pept1, without inferring an IRP2 cleavage site or typical yield.
Hydrolysis supplies the same alanine pool used by AARS1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l11_pept1 as hyd
from runs.contributions.l06_fbxl5_ireb2 import products
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TripeptideRelease(Component):
    source = (
        "Assume buffered water and an effective cut at half the unit "
        "l11_pept1 digestion rate to include access to spindle cavities."
    )
    spindle: Stock = reads_amount(U)
    peptides: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    tripeptide: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    trim = cycle(rate=cleavage * spindle * peptides,
                 per_cycle=[move(1, peptides, residual), form(1, tripeptide)],
                 publish_extent=True)


class IntracellularHydrolysis(hyd.PeptideDigestion):
    source = (
        "Assume the same cytosolic peptidase activity can hydrolyze "
        "matching intracellular tripeptides at 2/(U T). Keep separate "
        "products for the two untyped residues to preserve dietary totals."
    )


active = cell.stock(cytosol, "active_tpp2_spindle", U)
shortened = cell.stock(cytosol, "trimmed_irp2_peptide_equivalents", U)
tri = cell.stock(cytosol, "irp2_tripeptide", U)
other = cell.stock(cytosol, "irp2_other_recovered_residues", U)
parts: tuple[Component, ...] = (
    TripeptideRelease(spindle=active, peptides=products, residual=shortened, tripeptide=tri),
    IntracellularHydrolysis(enzyme=hyd.peptidase, peptide=tri, ala=hyd.alanine, other=other),
    synthesis(active, 0.05 * U / T, source="Assume balanced assembly at 1 U as for peptide digestion."),
    degradation(active, 0.05 / T, source="Borrow cytosolic peptidase lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, shortened: 0 * U, tri: 0 * U, other: 0 * U}
