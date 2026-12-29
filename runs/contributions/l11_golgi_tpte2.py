"""Golgi TPIP returns kinase-made PI(3,4)P2 to the PI4P used by OSBP.

With TGN PI3KC2alpha recruited, compare Golgi PI4P, OSBP sterol exchange
and free phosphate with and without a Golgi TPIP pulse. The kinase adds
one ATP phosphate to PI4P, the phosphatase frees it again, so the pair
is an ATP-spending loop that holds PI4P away from exchange only while
phosphatase is absent. Default enzyme is zero. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_golgi_pik3c2a import recruited
from runs.contributions.l11_osbp import pip
from runs.contributions.l11_tpte2 import PatchDephosphorylation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GolgiPiFourPThreeKinase(Component):
    source = (
        "R-HSA-1675928 O00443 RHEA:18373, the PI4P branch of the TGN "
        "cohort in l11_golgi_pik3c2a. PMID 8999962 PI and PI4P are "
        "both substrates in vitro. PMID 10766823 kinase in coated "
        "vesicles, PMID 11239472 clathrin binds the N-terminal region "
        "and raises activity toward phosphorylated inositides. Read the "
        "shared Golgi clathrin capacity as a saturating gain without "
        "occupying it. Assume 0.3 of full activity without clathrin and "
        "a 1 U half response, fold change not transferred. Borrow the "
        "beta isoform 0.12 U ATP midpoint and 1/T clathrin-saturated "
        "turnover at unit Golgi PI4P. Dilute mass action on both lipids, "
        "so neither occupies the kinase. The PI branch keeps no clathrin "
        "term. PIK3C2G in the catalyst set is not modeled. Copies and "
        "half-life of PIK3C2A are cited with the mobile pool in "
        "l11_pik3c2a, which owns its supply and loss."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(0.3, within=(0, 1))
    _gain = basal + (1 - basal) * coat / (1 * U + coat)
    convert = cycle(rate=activity * _gain * enzyme * substrate * atp / (atp + 0.12 * U),
                    per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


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
    GolgiPiFourPThreeKinase(enzyme=recruited, substrate=pip, product=pi34p2, atp=atp_c,
                            adp=adp_c, coat=lattice).named("l11b_golgi_pik3c2a_pi34p2"),
    GolgiBisDephosphorylation(enzyme=enzyme, substrate=pi34p2, product=pip,
                              released=phosphate_c).named("l11b_golgi_tpip_pi34p2"),
    synthesis(enzyme, 0 * U / T, source="Optional Golgi TPIP pulse, no TPTE2 translation modeled."),
    degradation(enzyme, 0.05 / T, source="Borrow the 20 T lifetime of the ER patch cohort."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, pi34p2: 0 * U}
