"""Use the Gly-Pro reactant in MAR11414 despite the reversed title.
Compare cytosolic glycylproline pulse on/off at equal PAT1 import.
Each hydrolysis returns one glycine for GART and one proline for
EPRS1. Begin after peptide release, without assumed collagen turnover.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l06_pat1 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlyProCleavage(Component):
    source = (
        "P12955 prolidase. Human control erythrocyte prolidase I "
        "homodimer Gly-Pro Km 2.90 +/- 0.22 mM PMID 2317925. Borrow "
        "central value at local 1 mM/U peptide, assume competent "
        "metal-loaded dimer turnover 1/T as for CNDP2 comparison. "
        "Buffer water. Pro-Gly is a distinct substrate and excluded."
    )
    dimer: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    pro: Stock = reads_amount(U)
    km = parameter(2.90 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * dimer * peptide / (peptide + km),
        per_cycle=[spend(1, peptide), form(1, gly), form(1, pro)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_pepd_dimer", U)
gly_pro = cell.stock(cytosol, "glycyl_l_proline", U)
route = GlyProCleavage(dimer=active, peptide=gly_pro, gly=glycine, pro=free)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume balanced assembly at 1 U dimers."),
    degradation(active, 0.05 / T, source="Borrow CNDP2 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, gly_pro: 0 * U}
