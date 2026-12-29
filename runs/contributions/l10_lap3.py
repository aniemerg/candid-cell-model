"""Human-GEM MAR04328, RHEA:28784. Cytosolic LAP3 (P28838)
releases one cysteine for GCL and one glycine for GSS per CHAC2
cleavage. With OPLAH glutamate recovery this restores all three
amino acids. Complete recycling to GSH costs three ATP through the
existing OPLAH, GCL and GSS steps. No additional ATP for this cut.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l06_cth import cysteine
from runs.contributions.l06_oplah import dipeptide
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
    cys: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    k = parameter(0.5 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=k * enzyme * peptide,
                      per_cycle=[spend(1, peptide), form(1, cys), form(1, gly)],
                      publish_extent=True)


active = cell.stock(cytosol, "active_lap3", U)
reaction = DipeptideRecovery(enzyme=active, peptide=dipeptide, cys=cysteine, gly=glycine)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
