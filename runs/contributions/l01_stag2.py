"""Track STAG2-supported opposing attachments within the KMN cohort.

R03 CPX-5991, ComplexTab 640, Description and Complex properties. Use
pre-established cohesion after replication. Count one retained domain
per sister pair, without interpreting the (0) subunit multiplicities.
After envelope breakdown use the same mitotic compartment as l01_knl.

When counting MIS12 and KNL1, include two attached modules per paired U
in addition to the unpaired sites in l01_knl.attached. The three domain
states sum to the initial cohesion supply. No additional loading in mitosis.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l01_knl import attached
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OpposedAttachments(Component):
    source = (
        "PMID 25074805 reports impaired correction of kinetochore attachment "
        "errors with STAG2 deficiency in human cells. Distinguish sustained "
        "opposition from attachment itself. Assume two representative KMN "
        "sites per sister pair. Squared availability approximates joint "
        "occupancy of the two sides in a well mixed cohort. Neither sister "
        "identity nor orientation is resolved. Exclude the NDC80 bypass."
    )
    sites: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    lost: Stock = reads_amount(U)
    # Synthetic 1 T mean alignment time at unit site abundance. Use a
    # 10 T mean retention time so most cohesion persists over 4 T. Loss
    # indicates failed mechanical support, without modeling RAD21 cleavage.
    alignment = parameter(1 / (U * U * T), nonnegative=True)
    failure = parameter(0.1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(retained, capacity=ceiling * retained, grant=proportional)
    oppose = cycle(
        rate=alignment * retained * sites * sites,
        per_cycle=[spend(1, retained), spend(2, sites), form(1, paired)],
    )
    lapse = flow(source=retained, target=lost, rate=failure * retained)
    # Loss of opposition need not break the two microtubule contacts.
    separate = cycle(
        rate=failure * paired,
        per_cycle=[spend(1, paired), form(2, sites), form(1, lost)],
        publish_extent=True,
    )


retained = cell.stock(cytosol, "stag2_retained_domains", U)
paired = cell.stock(cytosol, "stag2_opposed_kmn_pairs", U)
lost = cell.stock(cytosol, "stag2_unsupported_domains", U)
opposition = OpposedAttachments(sites=attached, retained=retained, paired=paired, lost=lost)
parts: tuple[Component, ...] = (opposition,)
# Illustrative capacity for one U of KMN modules if supplied.
start: dict[Stock, Quantity] = {retained: 0.5 * U, paired: 0 * U, lost: 0 * U}
