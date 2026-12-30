"""Compare an optional enterocyte glycylleucine pulse (1 U) to
no uptake at fixed free amino acids. Follow LAT2 exchange and GART
glycine use. Count one leucine and one glycine per residual dipeptide.
The pulse begins after uptake and carries no implicit ongoing supply.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l11_lat2 import leucine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycylleucineHydrolase(Component):
    source = (
        "Enterocyte cytosolic activity PMID 244384. Assign to Q96KP4 "
        "per Human-GEM MAR11411 and broad dipeptidase specificity "
        "PMID 12473676. This isoform assignment is assumed. Exclude "
        "membrane DPEP1. Count metal-loaded sites, buffer water. Assume "
        "a 1 U half scale and 1/T turnover for partial pulse clearance."
    )
    sites: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    leu: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * sites * peptide / (peptide + 1 * U),
        per_cycle=[spend(1, peptide), form(1, gly), form(1, leu)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_cndp2_sites", U)
gly_leu = cell.stock(cytosol, "glycyl_l_leucine", U)
route = GlycylleucineHydrolase(sites=active, peptide=gly_leu, gly=glycine, leu=leucine)
# CNDP2 forms a 2-chain enzyme. Mature CNDP2 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
cndp2_assembly = homomer(
    "CNDP2", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q96KP4 (CNDP2), RHEA:67360. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    synthesis(cndp2_assembly.chain, 0.05 * U / T, source="Assume steady maturation at 1 U competent sites."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime. Hepatocyte half-lives 218 and 231 h "
                "(PMID 29449567) lack enterocyte and model time mapping."),
)
start: dict[Stock, Quantity] = {active: 1 * U, gly_leu: 0 * U}


# CNDP2 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "CNDP2", cndp2_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *cndp2_assembly.parts)
start.update(cndp2_assembly.start)
