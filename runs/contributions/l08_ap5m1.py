"""An assembly pulse upstream of existing lysosomal IDS processing.

Q9H0R1 row 675901 (IMP) and CPX-5181 roster support one AP5M1 per coat
complex. PMC4527494 reports abnormal endolysosomes after AP-5 loss,
not an IDS-specific defect. Test the indirect path from retrieval through
l09_nagpa receptor capacity and l09_ids delivery to remaining sulfated
substrate. No direct change in lysosomal enzyme rates is assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_ap5 import coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Ap5Completion(Component):
    source = (
        "PMID 22022230. Lump beta5, zeta and sigma5 into one available set. "
        "Assume productive association with mu5 and negligible dissociation "
        "during the pulse. After uncoating the intact adaptor is reused. "
        "One effective AP-5 complex per coat capacity unit is illustrative."
    )
    mu: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    # At 0.25 U each, association of 4/(U T) gives half assembly by
    # 1 T under equal-pool depletion, matching the uncoating timescale.
    association = parameter(4 / (U * T), nonnegative=True)
    complete = cycle(
        rate=association * mu * partners,
        per_cycle=[spend(1, mu), spend(1, partners), form(1, ready)],
        publish_extent=True,
    )


mu = cell.stock(cytosol, "free_ap5m1", U)
partners = cell.stock(cytosol, "available_ap5_partner_sets", U)
assembly = Ap5Completion(mu=mu, partners=partners, ready=coat)
parts: tuple[Component, ...] = (assembly,)
# Preserve the original assembled cohort. For de novo assembly set coat
# to zero, add 0.25 U partners and vary mu at fixed 1 U l08_ap5.membrane.
# Each subunit total includes free, ready coat and budding carrier states.
start: dict[Stock, Quantity] = {mu: 0 * U, partners: 0 * U}
