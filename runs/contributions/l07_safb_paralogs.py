"""PIAS1 can draw from SUMO2 or SUMO3 for SAFB1 corepression.

R-HSA-4085372, PMID 21527249. Human cell evidence groups SUMO2/3.
Retain their separate E2 charges but borrow equal transfer, SENP1
editing and HDAC3 recruitment from SUMO1. Assume both K231 and K294
carry the same paralog in a productive state. Mixed species and chains
remain unresolved. Each first event competes for the same bare SAFB1.

At equal scaffold and UBC9 compare charge biased toward SUMO2 or
SUMO3. Only the former directly competes for the DDX5 SUMO2 donor.
Both can withhold active HDAC3 from SLC2A4 while retaining H3K27ac
turnover. Include both singles once and double and bound twice per
paralog total. Only bound carries HDAC3, every state holds one SAFB1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_safb as s, l10_sumo2 as two, l10_sumo3 as three
from runs.nuclear_inventory import cell, nucleus


start: dict[Stock, Quantity] = {}
parts: tuple[Component, ...] = ()
for name, pool in (("safb1_sumo2", two), ("safb1_sumo3", three)):
    a, b, double, bound = (
        cell.stock(nucleus, f"{name}_{state}", U)
        for state in ("k231", "k294", "both", "both_hdac3")
    )
    start.update({a: 0 * U, b: 0 * U, double: 0 * U, bound: 0 * U})
    for i, (plain, tagged) in enumerate(((s.bare, a), (s.bare, b), (a, double), (b, double))):
        parts += (
            s.SafbTag(ligase=s.pias1, donor=pool.charged, discharged=s.free, client=plain,
                      modified=tagged).named(f"{name}_tag_{i}"),
            s.SafbEdit(protease=s.senp1, tagged=tagged, plain=plain,
                       sumo=pool.mature).named(f"{name}_edit_{i}"),
        )
    parts += (
        *(s.RemodelerAccess(pool=x).named(f"{name}_access_{i}") for i, x in enumerate((a, b, double))),
        s.SafbRecruitment(reader=s.hdac3_p, free=double, bound=bound).named(name + "_recruit"),
        s.SafbRemoval(enzyme=bound, marked=s.acetylated, plain=s.unmarked,
                      product=s.acetate).named(name + "_erase"),
    )
