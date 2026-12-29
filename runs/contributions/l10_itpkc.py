"""Compare ITPKC and ITPKB with the same PLC pulse. At limiting
calmodulin, higher calcium can suppress the C contribution to IP4
while increasing the B contribution. More active C competes with
INPP5A for IP3. One ATP transfers a phosphate to each retained ring.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l05_bdkrb2 import ip3
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_itpkb import ip4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicItpkc(Component):
    source = (
        "Q96DU7 RHEA:11020. Human isoform C assays PMID 11085927 "
        "show calcium inhibition relieved by calmodulin. Model only "
        "the cytosolic fraction (PMID 12747803). Assume half the "
        "enzyme protected by buffered calmodulin. Other sites respond "
        "inversely at l12_itpkb's calcium scale. Borrow its basal rate "
        "without inferring a measured intracellular effect."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    protected = parameter(0.5, within=(0, 1))
    midpoint = parameter(1 * U, within=(0.001, 1000))
    _available = enzyme * (midpoint + protected * ca) / (midpoint + ca)
    charge = cycle(rate=activity * _available * substrate * atp,
                   per_cycle=[move(1, substrate, product), move(1, atp, adp)],
                   publish_extent=True)


active = cell.stock(cytosol, "active_itpkc", U)
route = CytosolicItpkc(enzyme=active, substrate=ip3, product=ip4, ca=calcium, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional cytosolic cohort for isoform comparison."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime beyond PLC pulse."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
