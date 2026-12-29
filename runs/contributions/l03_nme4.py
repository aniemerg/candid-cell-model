"""O00746 RHEA:44640. PMID 18635542 membrane association
and hexameric NDPK-D. Choose peripheral inner membrane sites
facing the IMS. Assume rapid exchange through outer membrane
pores with cytosolic nucleotides. No matrix entry assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dctd import dtdp, dttp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IMSPhosphotransfer(Component):
    source = (
        "EC 2.7.4.6. Count individual sites on assembled hexamers. "
        "Select dTDP in an ATP-rich pulse, implicit Mg. Choose two "
        "forward steps of 0.5 T each at unit reactants to match "
        "cytosolic NDPK throughput. Omit reverse exchange."
    )
    resting: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    rate_constant = parameter(2 / (U * T), nonnegative=True)
    prime = cycle(
        rate=rate_constant * resting * donor,
        per_cycle=[move(1, resting, charged), move(1, donor, released)],
    )
    transfer = cycle(
        rate=rate_constant * charged * acceptor,
        per_cycle=[move(1, charged, resting), move(1, acceptor, product)], publish_extent=True,
    )


active = cell.stock(cytosol, "ims_nme4_sites", U)
charged = cell.stock(cytosol, "ims_nme4_phosphohistidine", U)
route = IMSPhosphotransfer(resting=active, charged=charged, donor=atp_c, released=adp_c,
                          acceptor=dtdp, product=dttp)
parts: tuple[Component, ...] = (
    route, Access(pool=dtdp).named("dtdp_access"), Access(pool=active).named("nme4_access"),
    synthesis(active, 0 * U / T, source="Optional assembled NME4 pulse."),
    degradation(active, 0.05 / T, source="Assume DTYMK lifetime for resting sites."),
)
# Vary NME4 at equal dTMP. dTTP can inhibit DCTD. ADP formed here
# equals cumulative transfers plus phosphate retained on charged sites.
start: dict[Stock, Quantity] = {active: 0 * U, charged: 0 * U}
