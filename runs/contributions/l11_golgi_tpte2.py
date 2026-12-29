"""Golgi TPIP returns kinase-made PI(3,4)P2 to the PI4P used by OSBP.

With TGN PI3KC2alpha recruited, compare Golgi PI4P, OSBP sterol exchange
and free phosphate with and without a Golgi TPIP pulse. The kinase adds
one ATP phosphate to PI4P, the phosphatase frees it again, so the pair
is an ATP-spending loop that holds PI4P away from exchange only while
phosphatase is absent. Default enzyme is zero. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_golgi_pik3c2a import recruited
from runs.contributions.l11_osbp import pip
from runs.contributions.l11_pik3c2b import EndosomePiThreeKinase
from runs.contributions.l11_tpte2 import PatchDephosphorylation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GolgiPiFourPThreeKinase(EndosomePiThreeKinase):
    source = (
        "R-HSA-1675928 O00443 RHEA:18373, the PI4P branch of the TGN "
        "cohort in l11_golgi_pik3c2a. PMID 8999962 PI and PI4P are "
        "both substrates in vitro. Borrow the beta isoform 0.12 U ATP "
        "midpoint and 1/T turnover at unit Golgi PI4P. Dilute mass "
        "action on both lipids, so neither occupies the kinase and "
        "their relative preference is not represented. PIK3C2G omitted."
    )


class GolgiBisDephosphorylation(PatchDephosphorylation):
    source = (
        "R-HSA-1676204 Q6XPS3. PMID 11716755 TPIP alpha removes the "
        "3-phosphate of PI(3,4)P2 among other 3-phosphoinositides in "
        "vitro, TPIP beta and TPTE P56180 are inactive. PMID 14659893 "
        "expression in secondary spermatocytes or prespermatids and "
        "ER or Golgi isoform localization. Assume the Golgi form keeps "
        "alpha activity, not measured. Borrow 1/T dilute hydrolysis at "
        "unit enzyme from the ER patch. Water buffered. A testis-type "
        "pulse, zero in other cell states."
    )


enzyme = cell.stock(cytosol, "golgi_active_tpip", U)
pi34p2 = cell.stock(cytosol, "golgi_pi34p2", U)
parts: tuple[Component, ...] = (
    GolgiPiFourPThreeKinase(enzyme=recruited, substrate=pip, product=pi34p2,
                            atp=atp_c, adp=adp_c).named("l11b_golgi_pik3c2a_pi34p2"),
    GolgiBisDephosphorylation(enzyme=enzyme, substrate=pi34p2, product=pip,
                              released=phosphate_c).named("l11b_golgi_tpip_pi34p2"),
    synthesis(enzyme, 0 * U / T, source="Optional Golgi TPIP pulse, no TPTE2 translation modeled."),
    degradation(enzyme, 0.05 / T, source="Borrow the 20 T lifetime of the ER patch cohort."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, pi34p2: 0 * U}
