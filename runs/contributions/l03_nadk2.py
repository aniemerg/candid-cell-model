"""Human mitochondrial NADK2, Q4G0N4 RHEA:18629.

PMID 23212377 reports apparent Km 0.022 mM NAD+ and 1.7 mM ATP.
Assume a common 1 mM/U accessible matrix scale for these two substrates
only. Select ATP-dependent phosphorylation with buffered Mg and protons.
Exclude polyphosphate and reduced substrate routes. NOCT returns NAD+
and phosphate while ME3 can reduce the product. The complete oxidized
kinase/phosphatase loop converts ATP to ADP and Pi with no net redox.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_oxidation import nad
from runs.contributions.l03_p5cs import nadp
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class MatrixNadKinase(Component):
    source = (
        "Use independent saturation as a two-substrate approximation. "
        "Assume 0.1/T per active enzyme at saturation to compare "
        "against the existing NOCT scale. Do not infer a steady ratio."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    phosphorylation = cycle(
        rate=turnover * enzyme * acceptor / (0.022 * U + acceptor) * donor / (1.7 * U + donor),
        per_cycle=[spend(1, acceptor), spend(1, donor), form(1, product), form(1, spent)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_nadk2", U)
reaction = MatrixNadKinase(enzyme=active, acceptor=nad, product=nadp, donor=atp_m, spent=adp_m)
# NADK2 (UniProt Q4G0N4, RHEA:18629) supplies the matrix pool read by MatrixNadKinase.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "NADK2", active, 0.05 * U / T,
    source='Assume import and assembly maintain unit active NADK2.',
    route="matrix", existing_message=True,
)
parts: tuple[Component, ...] = (
    reaction,
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow matrix NOCT lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
start.update(expression_birth.start)
