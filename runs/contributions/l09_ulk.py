"""Nutrient-limited initiation upstream of the shared LC3 closure step.

R03 CPX-373 Description, ECO:0000353. Russell et al., Nat Cell Biol
2013 doi:10.1038/ncb2757 link nutrient limitation to ULK-dependent
Beclin-1 phosphorylation in ATG14L complexes in mammalian cells.
Separate phosphorylation from subsequent cargo loading. Count one
Beclin-containing patch per cargo packet without assigning a human
residue number, ATG101 stoichiometry or absolute vesicle size.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_phagophore import cargo
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Initiation(Component):
    source = (
        "CPX-373 GO:0004674. Assume active ULK at nutrient limitation, "
        "one ATP per patch phosphorylation. Collapse local lipid signaling "
        "and recruitment to one step returning dephosphorylated sites. "
        "Assume separate phosphatase capacity in excess. At unit amounts "
        "each step runs at 1 U/T to resolve the delay before closure."
    )
    kinase: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    clustered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(
        rate=activity * kinase * site * atp,
        per_cycle=[spend(1, site), spend(1, atp), form(1, primed), form(1, adp)],
    )
    load = cycle(
        rate=loading * primed * client,
        per_cycle=[spend(1, primed), spend(1, client), form(1, clustered), form(1, site)],
        publish_extent=True,
    )


kinase = cell.stock(cytosol, "active_ulk1_atg13_fip200_atg101", U)
site = cell.stock(cytosol, "unprimed_beclin_atg14_sites", U)
primed = cell.stock(cytosol, "primed_beclin_atg14_sites", U)
client = cell.stock(cytosol, "pending_bulk_autophagy_cargo", U)
initiation = Initiation(kinase=kinase, site=site, primed=primed, client=client,
                        clustered=cargo, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    initiation,
    synthesis(kinase, 0.1 * U / T, source="Assume assembly maintaining 1 U active under scarcity."),
    degradation(kinase, 0.1 / T, source="Borrow the 10 T lifetime of LC3 closure machinery."),
)
# Supply site and client together for the scarcity cohort. Preclustered
# cargo bypasses initiation. Site plus primed stays fixed as cargo moves
# through clustered, closed and lysosome-delivered states.
start: dict[Stock, Quantity] = {kinase: 1 * U, site: 0 * U, primed: 0 * U, client: 0 * U}
