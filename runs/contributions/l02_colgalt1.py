"""Track the exposed alpha5(IV) lysine through sequential ER glycosylation.

Q8NBJ5 RHEA:12637. Human LH3 and COLGALT1 structures and activity
(doi:10.1038/s41467-025-57768-9) support galactosylation between
PLOD3 hydroxylation and PLOD3 glucosylation. Apply the order to the
existing representative collagen IV site. Use active pools directly,
without assigning obligate assembly, stoichiometry or channeling.
Either glycosylation can be skipped before the P3H2 window.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l02_plod3 import hyl
from runs.contributions.l02_uggt2 import udp
from runs.contributions.l02_lh3_donor import loaded, spent
from runs.contributions.l03_collagen_iv import collagen
from runs.contributions.l05_ugt8 import donor as galactose
from runs.contributions.l08_p3h2 import nascent
from runs.protein_turnover import degradation, synthesis


class HydroxylysineProcessing(Component):
    source = (
        "Q8NBJ5 UDP-Gal Km 18.7 and 29.9 micromolar at 37 C pH 7.4 "
        "(PMIDs 19075007 and 22216269). Use the former at an assumed "
        "20 micromolar per U ER UDP-Gal. Use low acceptor occupancy, "
        "buffered cofactors and protons. Choose 0.5/T at half donor and "
        "unit enzyme, matching escape. Borrow P3H2 timescale for the "
        "glucose step and allow both routes unit demand before sharing."
    )
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    hyl: Stock = reads_amount(U)
    gal_hyl: Stock = reads_amount(U)
    nascent: Stock = reads_amount(U)
    gal: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    half = parameter((18.7 / 20) * U, within=(0.001, 1000))
    first = parameter(1 / (U * T), nonnegative=True)
    second = parameter(1 / (U * T), nonnegative=True)
    folding = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    donor_access = share(gal, capacity=limit * gal, grant=proportional)
    site_access = share(hyl, capacity=limit * hyl, grant=proportional)
    intermediate_access = share(gal_hyl, capacity=limit * gal_hyl, grant=proportional)
    galactosylate = cycle(rate=first * enzyme * hyl * gal / (half + gal),
                          per_cycle=[move(1, hyl, gal_hyl), move(1, gal, udp)], publish_extent=True)
    glucosylate = cycle(rate=second * loaded * gal_hyl,
                        per_cycle=[move(1, gal_hyl, nascent), move(1, loaded, spent)], publish_extent=True)
    skip_both = flow(source=hyl, target=nascent, rate=folding * hyl)
    skip_second = flow(source=gal_hyl, target=nascent, rate=folding * gal_hyl)


active = collagen("er_active_colgalt1")
gal_hyl = collagen("er_early_alpha5_gal_hyl")
route = HydroxylysineProcessing(enzyme=active, loaded=loaded, hyl=hyl, gal_hyl=gal_hyl,
                                nascent=nascent, gal=galactose, spent=spent, udp=udp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume steady ER maturation at 1 U."),
    degradation(active, 0.05 / T, source="Borrow LH3 illustrative 20 T lifetime."),
)
# At fixed early chain and UDP-sugar inputs vary active COLGALT1.
# Compare UGT8 transfer and P3H2 substrate arrival. Include Hyl and
# Gal-Hyl in chain totals. Include LH3-bound UDP in release totals.
start: dict[Stock, Quantity] = {active: 1 * U, gal_hyl: 0 * U}
