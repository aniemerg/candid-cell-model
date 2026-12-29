"""O60543 RHEA:39011. PMC4755750 supports CIDEA-dependent
lipid transfer at apposed droplet monolayers. Select an optional
adipocyte cohort with phosphatidic acid available. Treat exposed
PNPLA2 substrate as donor TAG, excluding PLIN-bound molecules.
Track intact transfer into larger droplets. No acyl chains released
during transfer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l05_pnpla2 import lipase, tag, dag, palmitate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DropletExchange(Component):
    source = (
        "Assume preformed contact sites and net flow toward larger "
        "droplets at fixed size disparity. Choose unit transfer time. "
        "At twice donor radius, surface per volume halves. Scale the "
        "PNPLA2 0.5/(U T) dilute coefficient accordingly as a hypothesis."
    )
    sites: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    recipient: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(0.25 / (U * T), nonnegative=True)
    enlarge = flow(source=donor, target=recipient, rate=transfer * sites * donor, publish_total=True)
    mobilize = cycle(rate=cleavage * enzyme * recipient,
                     per_cycle=[spend(1, recipient), form(1, dag), form(1, acid)], publish_extent=True)


active = cell.stock(cytosol, "cidea_droplet_contacts", U)
large = cell.stock(cytosol, "recipient_droplet_sn2_palmitoyl_tag", U)
parts: tuple[Component, ...] = (
    DropletExchange(sites=active, donor=tag, recipient=large, enzyme=lipase, dag=dag, acid=palmitate),
    synthesis(active, 0 * U / T, source="Optional adipocyte contact cohort."),
    degradation(active, 0.1 / T, source="Borrow PNPLA2 10 T mean lifetime."),
)
# At fixed donor TAG vary contact sites. Recipient inventory plus
# recipient lipolysis equals transfers. Both routes supply ACSL1.
start: dict[Stock, Quantity] = {active: 0 * U, large: 0 * U}
