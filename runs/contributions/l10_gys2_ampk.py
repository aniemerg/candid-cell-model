"""OPM-P54646-P54840. At equal hepatic input compare UDP release
as active alpha2-beta2-gamma1 rises. Retain one GYS2 set across
the free, GYG2-bound and four modified states. Sum occupancy times
amount to recover ATP spent on the pulse. As in l10_hepatic take
a closed cohort. GYS2 hepatocyte half-lives 455 and 438 h (PMID
29449567) support slow turnover but do not set the T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_ampk_eef2k import AMPKInput
from runs.contributions.l05_gamma1 import active, amp, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_hepatic import gys2, udp_glucose, glycogen, udp, GlycogenExtension
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HepaticMark(AMPKInput):
    source = (
        "PMID 22233421 recombinant AMPK directly phosphorylates GYS2 "
        "at site 2 (Ser7 in study). Select PRKAA2 catalysis within "
        "the shared gamma1 trimer conditionally, no isoform preference. "
        "Borrow GYS1 0.4/(U² T) per available chain and gamma1 tenfold "
        "ceiling. Assume independent sites, no reset or GYG2 capture "
        "after marking during the short pulse."
    )


class MarkedExtension(GlycogenExtension):
    source = (
        "PMID 22233421 reduced UDP-glucose affinity without Glc6P. "
        "Low Glc6P and dilute donor only. Assume each marked chain "
        "retains 20% of its original contribution to the 0.5/(U T) "
        "slope. Keep the other chains active."
    )


states = [gys2] + [cell.stock(cytosol, f"gys2_sets_{n}_site2_marks", U) for n in range(1, 5)]
parts: tuple[Component, ...] = (
    Access(pool=gys2).named("gys2_free_access"),
    *(HepaticMark(trimer=active, kinase=states[n-1], marked=states[n], atp=atp_c,
                  adp=adp_c, signal=amp, boost=9, activity=(0.4 * (5-n)) / (U * U * T)
                  ).named(f"gys2_mark_{n}") for n in range(1, 5)),
    *(MarkedExtension(active=states[n], donor=udp_glucose, residues=glycogen, released=udp,
                      activity=(0.5 * (1 - 0.2*n)) / (U * T)
                      ).named(f"gys2_extend_{n}") for n in range(1, 5)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states[1:]}
