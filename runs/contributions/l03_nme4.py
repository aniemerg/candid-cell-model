"""O00746 RHEA:44640. PMID 18635542 membrane association
and hexameric NDPK-D. Choose peripheral inner membrane sites
facing the IMS. Assume rapid exchange through outer membrane
pores with cytosolic nucleotides. No matrix entry assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dctd import dtdp, dttp
from runs.contributions.l04_nudt16 import idp
from runs.contributions.l10_itpa import itp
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
        "cytosolic NDPK throughput. dTTP was a forward sink here; "
        "R-HSA-482812 supplies the reverse charging step, which is in "
        "l10_nme4_reverse, and R-HSA-482804's GDP acceptor is in "
        "l10_nme4_gdp. Both read these same sites and this same "
        "phosphohistidine, so every arm competes for one charged enzyme."
    )
    resting: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    idp: Stock = reads_amount(U)
    itp: Stock = reads_amount(U)
    rate_constant = parameter(2 / (U * T), nonnegative=True)
    prime = cycle(
        rate=rate_constant * resting * donor,
        per_cycle=[move(1, resting, charged), move(1, donor, released)],
    )
    # MAR07895 RHEA:30350. Assume the same dilute coefficient for
    # both inosine directions and ADP return. Share phosphohistidine
    # with dTDP, permitting net transfer directly from ITP to dTDP.
    restore = cycle(rate=rate_constant * charged * released,
                    per_cycle=[move(1, charged, resting), move(1, released, donor)], publish_extent=True)
    from_itp = cycle(rate=rate_constant * resting * itp,
                     per_cycle=[move(1, resting, charged), move(1, itp, idp)], publish_extent=True)
    to_itp = cycle(rate=rate_constant * charged * idp,
                   per_cycle=[move(1, charged, resting), move(1, idp, itp)], publish_extent=True)
    transfer = cycle(
        rate=rate_constant * charged * acceptor,
        per_cycle=[move(1, charged, resting), move(1, acceptor, product)], publish_extent=True,
    )


active = cell.stock(cytosol, "ims_nme4_sites", U)
charged = cell.stock(cytosol, "ims_nme4_phosphohistidine", U)
route = IMSPhosphotransfer(resting=active, charged=charged, donor=atp_c, released=adp_c,
                          acceptor=dtdp, product=dttp, idp=idp, itp=itp)
parts: tuple[Component, ...] = (
    Access(pool=charged).named("charged_nme4_access"),
    route, Access(pool=dtdp).named("dtdp_access"), Access(pool=active).named("nme4_access"),
    synthesis(active, 0 * U / T, source="Optional assembled NME4 pulse."),
    degradation(active, 0.05 / T, source="Assume DTYMK lifetime for resting sites."),
)
# Vary NME4 at equal dTMP. dTTP can inhibit DCTD. ADP formed here
# equals dTTP formed plus net ITP formed and change in charged sites,
# once the GDP arm in l10_nme4_gdp and the GTP and dTTP charging steps in
# l10_nme4_reverse are counted alongside these cycles.
start: dict[Stock, Quantity] = {active: 0 * U, charged: 0 * U}
