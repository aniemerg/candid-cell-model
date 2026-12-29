"""Matrix OGDH complex links IDH3 output to succinyl-CoA use.

PMID 9655939, human OGDH reductive succinylation. P36957 RHEA:15213
in the CoA-acylating direction. Reuse l03_dhtkd1's three-step chemistry
and assumed rates with a distinct OGDH-associated DLST and DLD cohort.
The four-carbon intermediate here is succinyl, not glutaryl. Assume
forward transfer at low succinyl-CoA, buffered protons, bound ThDP and
FAD. No independent NADH yield until the arm returns to disulfide.

Count oxidized, succinylated and reduced arms together, adjusting for
replacement of idle arms. At zero initial acylation CO2 production
equals succinyl-CoA release plus remaining succinylated arms.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_dhtkd1 import OxoadipateCycle
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh3 import alpha_ketoglutarate, co2
from runs.contributions.l10_propionyl import succinyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


e1, oxidized, acylated, reduced, e3 = (
    cell.stock(matrix, name, U) for name in (
        "thdp_ogdh", "ogdh_dlst_disulfide", "ogdh_dlst_succinyl", "ogdh_dlst_dithiol", "ogdh_dld",
    )
)
route = OxoadipateCycle(
    e1=e1, e3=e3, substrate=alpha_ketoglutarate, gas=co2,
    oxidized=oxidized, acylated=acylated, reduced=reduced,
    free=coa, product=succinyl, acceptor=nad, donor=nadh,
).named("ogdh_succinyl_transfer")
parts: tuple[Component, ...] = (
    route,
    Access(pool=oxidized).named("ogdh_dlst_idle_access"),
    # DLD has one supply and one loss, in l03_dld. l03_kgd4 docks free
    # DLD onto this cohort through the KGD4 adaptor and returns it.
    *(part for enzyme in (e1, oxidized) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume mature matrix import including DLST lipoylation."),
        degradation(enzyme, 0.05 / T, source="Borrow 20 T OADH lifetime. Protect engaged DLST arms."),
    )),
)
start: dict[Stock, Quantity] = {
    e1: 1 * U, oxidized: 1 * U, acylated: 0 * U, reduced: 0 * U, e3: 1 * U,
}
