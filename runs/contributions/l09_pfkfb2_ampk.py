"""OPM-Q9Y478-O60825. PMID 11069105 supports direct AMPK
phosphorylation of heart PFK-2 at Ser466 in vitro. PRKAB1 is
the scaffold. Include alpha1-beta1-gamma2 and a matched pair
of conditional gamma3 trimers. OPM-P54646-O60825 supports alpha2
as a catalytic option. CPX-5843 assigns alpha2-beta1-gamma3 by
paralogy. No native cardiac abundance or preference inferred.
Compare F2,6BP and ATP consumption at matched total PFKFB2.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_pfkfb2 as basal
from runs.contributions.l05_ampk_eef2k import AMPKInput, active, amp, alpha2, gamma3
from runs.contributions.l05_gamma1 import active as gamma1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class HeartPfkMark(AMPKInput):
    source = (
        "Borrow eEF2K marking 0.4/T at unit AMPK and ATP with "
        "gamma2 AMP response. One ATP per competent site. Ignore "
        "dephosphorylation during the pulse and retain turnover."
    )


class PhosphoHeartPfk(basal.BasalHeartPfk):
    source = (
        "UniProt O60825 with AMPK, apparent Km 46 micromolar F6P "
        "and 4.7 micromolar F2,6BP. Borrow as marked-state values "
        "at 100 micromolar/U. Assume 1.5-fold kinase capacity "
        "and unchanged phosphatase capacity. Retain basal ATP scale."
    )


marked = cell.stock(cytosol, "pfkfb2_ps466_sites", U)
parts: tuple[Component, ...] = (
    Access(pool=basal.active).named("pfkfb2_basal_access"),
    HeartPfkMark(trimer=active, kinase=basal.active, marked=marked,
                 atp=basal.atp_c, adp=basal.adp_c, signal=amp, boost=9),
    # OPM-P54619-O60825. Gamma1 senses AMP on the LKB1-primed
    # alpha2-beta2-gamma1 trimer. Borrow the gamma1 allosteric
    # gain from eEF2K at the same basal rate as gamma3.
    HeartPfkMark(trimer=gamma1, kinase=basal.active, marked=marked,
                 atp=basal.atp_c, adp=basal.adp_c, signal=amp, boost=9).named("pfkfb2_a2b2g1"),
    # PMID 26542978 Fig 7. Little direct AMP activation for gamma3
    # at 5 mM ATP. Hold basal activity fixed for the alpha comparison.
    # Both catalytic variants spend the same unmodified site once.
    *(HeartPfkMark(trimer=trimer, kinase=basal.active, marked=marked,
                   atp=basal.atp_c, adp=basal.adp_c, signal=amp, boost=0).named(label)
      for label, trimer in (("pfkfb2_alpha2_gamma3", alpha2), ("pfkfb2_alpha1_gamma3", gamma3))),
    PhosphoHeartPfk(active=marked, sugar=basal.f6p, regulator=basal.f26bp, atp=basal.atp_c,
                    adp=basal.adp_c, pi=basal.phosphate_c,
                    half_sugar=0.46 * U, half_regulator=0.047 * U, kinase=1.5 / T),
    degradation(marked, 0.05 / T, source="Borrow unmarked PFKFB2 free lifetime."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
