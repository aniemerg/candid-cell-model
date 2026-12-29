"""Q16875, PMID 17499765. The apparent Km values of 10.2 µM
fructose 6-phosphate and 16.9 µM ATP describe kinase substrates.
At the assumed l09_pfkfb2 sugar scale of 100 µM/U and a separate
1 mM/U ATP convention these become 0.102 U and 0.0169 U.
RHEA:17289 is the distinct hydrolysis reaction, with buffered water.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_pfkfb4 import f26bp, f6p, atp_c, adp_c, phosphate_c
from runs.contributions.l05_ampk_eef2k import AMPKInput, amp
from runs.contributions.l10_alpha2 import active as alpha2_gamma3
from runs.contributions.l05_gamma1 import active as alpha2_gamma1
from runs.contributions.l10_ampk import active as trimer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BifunctionalPFKFB3(Component):
    source = (
        "PMC4196155 Fig 2A recombinant human kinase activities 38.4 "
        "versus 5.06 mU/mg for PFKFB3 and PFKFB4. Assume equal mass "
        "per active unit and scale relative to 1/T PFKFB4. Approximate "
        "dual substrate dependence with separable saturation despite "
        "substrate interaction. Assume 1% reverse capacity and borrow "
        "0.051 U PFKFB2 phosphatase half-response. PFKL sees altered "
        "substrate supply only, without an allosteric term."
    )
    active: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    kinase = parameter(7.59 / T, nonnegative=True)
    phosphatase = parameter(0.0759 / T, nonnegative=True)
    make = cycle(
        rate=kinase * active * sugar / (sugar + 0.102 * U) * atp / (atp + 0.0169 * U),
        per_cycle=[move(1, sugar, regulator), move(1, atp, adp)],
    )
    remove = cycle(
        rate=phosphatase * active * regulator / (regulator + 0.051 * U),
        per_cycle=[move(1, regulator, sugar), form(1, pi)],
    )


class Ser461Transfer(AMPKInput):
    source = (
        "OmniPath Q9Y478-Q16875. PMID 12065600, inducible PFK-2 "
        "in activated monocytes. Use the alpha1 catalytic subunit "
        "of alpha1-beta1-gamma2. Beta1 is a scaffold. Borrow eEF2K "
        "0.4/(U² T) basal and gamma2 AMP response. Assume mark "
        "persists until degradation during this short pulse."
    )


# Marsin et al. 2002 Table I, in vitro AMPK phosphorylation of
# inducible PFK-2. Borrow 2.5-fold kinase Vmax with unchanged
# substrate Km. Assume reverse activity and loss unchanged.
marked = cell.stock(cytosol, "pfkfb3_s461p_sites", U)
active = cell.stock(cytosol, "active_pfkfb3_sites", U)
parts: tuple[Component, ...] = (
    # OmniPath P54646-Q16875. Conditional transfer of the AMPK
    # substrate assignment to two supplied alpha2 complexes. No
    # measured isoform preference. Borrow AMP gain only for gamma1
    # per PMID 26542978 Fig 7. Both see the same free S461 sites.
    *(Ser461Transfer(trimer=pool, kinase=active, marked=marked, atp=atp_c, adp=adp_c,
                     signal=amp, boost=gain).named(label)
      for pool, gain, label in ((alpha2_gamma1, 9, "ampk_a2b2g1_pfkfb3"),
                                (alpha2_gamma3, 0, "ampk_a2b1g3_pfkfb3"))),
    Ser461Transfer(trimer=trimer, kinase=active, marked=marked, atp=atp_c, adp=adp_c,
                   signal=amp, boost=9).named("ampk_a1b1g2_pfkfb3"),
    BifunctionalPFKFB3(active=marked, sugar=f6p, regulator=f26bp, atp=atp_c,
                      adp=adp_c, pi=phosphate_c, kinase=2.5 * 7.59 / T).named("pfkfb3_s461p"),
    Access(pool=active).named("pfkfb3_site_access"),
    degradation(marked, 0.05 / T, source="Match unmarked 20 T mean lifetime."),
    BifunctionalPFKFB3(active=active, sugar=f6p, regulator=f26bp, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(active, 0.005 * U / T, source="Assume 0.1 U sites to keep capacity comparable to PFKFB4."),
    degradation(active, 0.05 / T, source="Borrow PFKFB4 20 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 0.1 * U, marked: 0 * U}
