"""An optional second ER galactosyltransferase supplies the same LH3 substrate.

Q8IYK4 RHEA:12637, PMID 19075007. Human recombinant GLT25D2 acts on
collagen hydroxylysine with acceptor-dependent activity and restricted
tissue expression. Assume the selected alpha5(IV) site is accessible in
a coexpressing cell. Reuse l02_colgalt1 donor and site limits, folding
escape and downstream PLOD3 glucosylation. No glucose transfer by GLT25D2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_colgalt1 import gal_hyl
from runs.contributions.l02_plod3 import hyl
from runs.contributions.l03_collagen_iv import collagen
from runs.contributions.l05_ugt8 import donor, udp
from runs.protein_turnover import degradation, synthesis


class AlternateGalactosylation(Component):
    source = (
        "Q8IYK4 reports UDP-Gal Km 33.5 micromolar. Use the COLGALT1 "
        "comparison scale of 20 micromolar/U and same illustrative "
        "1/T fractional conversion at unit enzyme and saturating donor. "
        "No relative abundance or catalytic advantage assumed."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    half = parameter((33.5 / 20) * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(rate=activity * active * site * donor / (half + donor),
                     per_cycle=[move(1, site, product), move(1, donor, released)], publish_extent=True)


active = collagen("er_active_colgalt2")
route = AlternateGalactosylation(active=active, donor=donor, site=hyl, product=gal_hyl, released=udp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional coexpression in the selected ER context."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime like COLGALT1."),
)
# Split a fixed active enzyme supply between isoforms. Compare LH3
# glucosylation at limiting and abundant UDP-Gal. Both isoform extents
# contribute one galactose to chains and one UDP per transfer.
start: dict[Stock, Quantity] = {active: 0 * U}
