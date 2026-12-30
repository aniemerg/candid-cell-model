"""Human mitochondrial NADK2, Q4G0N4 RHEA:18629.

PMID 23212377 reports apparent Km 0.022 mM NAD+ and 1.7 mM ATP.
Assume a common 1 mM/U accessible matrix scale for these two substrates
only. Select ATP-dependent phosphorylation with buffered Mg and protons.
Exclude polyphosphate and reduced substrate routes. NOCT returns NAD+
and phosphate while ME3 can reduce the product. The complete oxidized
kinase/phosphatase loop converts ATP to ADP and Pi with no net redox.

Q4G0N4, PMID 23212377.
Use the existing matrix NADP+ product together with NADPH and
NADH as inhibitors. No reduced nucleotide is spent by this ATP
route. Assume one effective inhibitory response with a common
denominator and 0.25 residual capacity. Its apparent midpoints are
1 U NADP+, 0.25 U NADPH and 4 U NADH. Independent site counts,
binding order and inhibition constants are unresolved. The
reported substrate Km values do not fix these choices.
Regulatory binding is rapid. Neglect sequestration of the signal.
The original enzyme inventory and reaction balances are retained.
"""

from runs.contributions.l03_oxidation import nadh as feedback_nadh
from runs.contributions.l03_p5cs import nadph as feedback_nadph
from runs.oligomerization import homomer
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
        "Q4G0N4, PMID 23212377. Assume rapid regulatory occupancy. "
        "Use independent saturation as a two-substrate approximation. "
        "Assume 0.1/T per active enzyme at saturation to compare "
        "against the existing NOCT scale. Do not infer a steady ratio."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    nadph: Stock = reads_amount(U)
    nadp_half = parameter(1 * U, within=(0.0001, 1000))
    nadph_half = parameter(0.25 * U, within=(0.0001, 1000))
    nadh_half = parameter(4 * U, within=(0.0001, 1000))
    residual = parameter(0.25, within=(0, 1))
    _weight = product / nadp_half + nadph / nadph_half + nadh / nadh_half
    _response = (1 + residual * _weight) / (1 + _weight)
    turnover = parameter(0.1 / T, nonnegative=True)
    phosphorylation = cycle(
        rate=turnover * _response * enzyme * acceptor / (0.022 * U + acceptor) * donor / (1.7 * U + donor),
        per_cycle=[spend(1, acceptor), spend(1, donor), form(1, product), form(1, spent)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_nadk2", U)
reaction = MatrixNadKinase(
    nadh=feedback_nadh,
    nadph=feedback_nadph,
    enzyme=active,
    acceptor=nad,
    product=nadp,
    donor=atp_m,
    spent=adp_m,
)
# NADK2 forms a 2-chain enzyme. Mature NADK2 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
nadk2_assembly = homomer(
    "NADK2", matrix, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q4G0N4 (NADK2), RHEA:18629. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# Final delivery supplies free NADK2 chains for the assembly route.
expression_birth = expression_sources.supply(
    "NADK2", nadk2_assembly.chain, 0.05 * U / T,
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
parts = (*parts, *nadk2_assembly.parts)
start.update(nadk2_assembly.start)
