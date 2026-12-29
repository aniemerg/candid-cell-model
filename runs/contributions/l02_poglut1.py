"""Supply conventional EGF O-glucose sites to GXYLT1 and GXYLT2.

Q8NBL1, PMID 21081508 and PMID 28775322. Focus on glucose transfer
to a folded EGF repeat in the ER lumen. Keep the separate POGLUT3
reporter out. Direct O-xylose (RHEA:62016) is a different product,
so its formation cannot supply the O-glucose extension pathway here.
Use the original secretory transit approximation after glycosylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_uggt2 import donor, udp
from runs.contributions.l12_gxylt2 import glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EGFGlucosylation(Component):
    source = (
        "Q8NBL1 PMID 21081508 lists UDP-Glc Km 72 micromolar and "
        "7.6 pmol/min/microgram enzyme. Assume 100 micromolar per U "
        "for luminal UDP-Glc alone. Use 0.72 U donor half-response "
        "with dilute acceptor. No mass or time calibration, so assume "
        "1/T at unit enzyme and saturating donor as for POGLUT3. "
        "Ignore direct xylose competition for this glucose-favored site."
    )
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(0.72 * U, within=(0.001, 1000))
    attach = cycle(rate=activity * enzyme * site * donor / (half + donor),
                   per_cycle=[move(1, site, product), move(1, donor, released)], publish_extent=True)


active = cell.stock(cytosol, "er_poglut1", U)
site = cell.stock(cytosol, "er_poglut1_egf_site", U)
route = EGFGlucosylation(enzyme=active, site=site, product=glucose, donor=donor, released=udp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Assume steady ER delivery at 1 U."),
    degradation(active, 0.1 / T, source="Match POGLUT3 illustrative 10 T lifetime."),
)
# Replace premodified input with folded sites and compare extension at
# matched UDP-Xyl with low vs high UDP-Glc. Include bare, glucosylated,
# single and double extension states in the site total.
start: dict[Stock, Quantity] = {active: 1 * U, site: 0 * U}
