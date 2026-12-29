"""OPM-Q9Y478-O60825. PMID 11069105 supports direct AMPK
phosphorylation of heart PFK-2 at Ser466 in vitro. PRKAB1 is
the scaffold. Choose the alpha1 catalytic subunit in the existing
alpha1-beta1-gamma2 trimer, without assigning isoform preference.
Compare F2,6BP and ATP consumption at matched total PFKFB2.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_pfkfb2 as basal
from runs.contributions.l05_ampk_eef2k import AMPKInput, active, amp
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
    PhosphoHeartPfk(active=marked, sugar=basal.f6p, regulator=basal.f26bp, atp=basal.atp_c,
                    adp=basal.adp_c, pi=basal.phosphate_c,
                    half_sugar=0.46 * U, half_regulator=0.047 * U, kinase=1.5 / T),
    degradation(marked, 0.05 / T, source="Borrow unmarked PFKFB2 free lifetime."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
