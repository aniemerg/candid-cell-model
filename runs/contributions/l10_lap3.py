"""Human-GEM MAR04328, RHEA:28784. Cytosolic LAP3 (P28838)
releases one cysteine for GCL and one glycine for GSS per CHAC2
cleavage. With OPLAH glutamate recovery this restores all three
amino acids. Complete recycling to GSH costs three ATP through the
existing OPLAH, GCL and GSS steps. No additional ATP for this cut.
"""

from runs.oligomerization import homomer
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs import expression_sources
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l06_cth import cysteine
from runs.contributions.l06_oplah import dipeptide
from runs.contributions.l11_lat2 import leucine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DipeptideRecovery(Component):
    source = (
        "PMC7173439, manganese-dependent cytosolic leucyl aminopeptidase. "
        "Assume competent metal-loaded sites and buffered water. Borrow "
        "the CHAC2 dilute cleavage scale of 0.5/(U T)."
    )
    enzyme: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    cys: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    k = parameter(0.5 / (U * T), nonnegative=True)
    # MAR07149 P28838. A finite cytosolic Leu-Leu pulse represents
    # prior proteolysis. Compare LAT2 access and GSS recovery.
    # Assume equal 1 U binding scales and retain the dilute slope
    # of Cys-Gly cleavage. Each Leu-Leu releases two L-leucines.
    _capacity = k * enzyme / (1 + (peptide + pair) / (1 * U))
    leucyl = cycle(rate=_capacity * pair,
                   per_cycle=[spend(1, pair), form(2, free)], publish_extent=True)
    hydrolyze = cycle(rate=_capacity * peptide,
                      per_cycle=[spend(1, peptide), form(1, cys), form(1, gly)],
                      publish_extent=True)


active = cell.stock(cytosol, "active_lap3", U)
pair = cell.stock(cytosol, "leucylleucine", U)
reaction = DipeptideRecovery(enzyme=active, peptide=dipeptide, cys=cysteine, gly=glycine,
                             pair=pair, free=leucine)
# LAP3 forms a 6-chain enzyme. Mature LAP3 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
lap3_assembly = homomer(
    "LAP3", cytosol, active, ((1, 1, 2), (1, 2, 3), (3, 3, 6)),
    particles=False, association=2 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P28838 (LAP3), RHEA:60444, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(lap3_assembly.chain, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, pair: 0 * U}


# LAP3 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "LAP3", lap3_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *lap3_assembly.parts)
start.update(lap3_assembly.start)
