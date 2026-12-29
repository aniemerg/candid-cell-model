"""Nutrient-limited initiation upstream of the shared LC3 closure step.

R03 CPX-373 Description, ECO:0000353. Russell et al., Nat Cell Biol
2013 doi:10.1038/ncb2757 link nutrient limitation to ULK-dependent
Beclin-1 phosphorylation in ATG14L complexes in mammalian cells.
Separate phosphorylation from subsequent cargo loading. Count one
Beclin-containing patch per cargo packet without assigning a human
residue number, ATG101 stoichiometry or absolute vesicle size.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_ampk import active as ampk
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class Initiation(Component):
    source = (
        "CPX-373 GO:0004674. Assume active ULK at nutrient limitation, "
        "one ATP per patch phosphorylation. Resolve local lipid signaling "
        "and recruitment separately in l09_pi3p. "
        "Assume separate phosphatase capacity in excess. At unit amounts "
        "each step runs at 1 U/T to resolve the delay before closure."
    )
    kinase: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(
        rate=activity * kinase * site * atp,
        per_cycle=[spend(1, site), spend(1, atp), form(1, primed), form(1, adp)],
    )


class EnergyActivation(Component):
    source = (
        "Reactome R-HSA-5665868 and Kim et al. PMID 21258367, glucose "
        "starvation in mammalian cells. Use the activation direction "
        "only for this nutrient-limited cohort. Lump phosphorylation "
        "sites into one ATP equivalent. Assume a 1 T activation time "
        "at unit active AMPK and ATP, matching Beclin priming. "
        "Assume phosphatase excess, 10 T mean persistence."
    )
    regulator: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.1 / T, nonnegative=True)
    activate = cycle(rate=activity * regulator * resting * atp,
                     per_cycle=[spend(1, resting), spend(1, atp), form(1, active), form(1, adp)])
    relax = cycle(rate=reset * active,
                  per_cycle=[spend(1, active), form(1, resting), form(1, pi)])


resting = cell.stock(cytosol, "resting_ulk1_atg13_fip200_atg101", U)
kinase = cell.stock(cytosol, "active_ulk1_atg13_fip200_atg101", U)
site = cell.stock(cytosol, "unprimed_beclin_atg14_sites", U)
primed = cell.stock(cytosol, "primed_beclin_atg14_sites", U)
client = cell.stock(cytosol, "pending_bulk_autophagy_cargo", U)
initiation = Initiation(kinase=kinase, site=site, primed=primed,
                        atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    initiation,
    EnergyActivation(regulator=ampk, resting=resting, active=kinase, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(resting, 0.1 * U / T, source="Assume 0.1 U per T assembly. NEDD4L now owns loss."),
)
# Supply site, lipid and client together for the scarcity cohort. Preclustered
# cargo bypasses initiation. Site plus primed plus recruited stays fixed as cargo moves
# through clustered, closed and lysosome-delivered states.
start: dict[Stock, Quantity] = {resting: 0 * U, kinase: 1 * U, site: 0 * U, primed: 0 * U, client: 0 * U}
