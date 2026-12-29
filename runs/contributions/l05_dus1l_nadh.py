"""Q6P1R4 RHEA:53380. Follow the reductive direction. Human
reconstitution PMID 39354220 supports NADH as well as NADPH.
Use the same site-count approximation as l04_dus1l for U16/U17
in cytosolic tRNA-Tyr. Each site can use either donor. No
separate enzyme inventory. Buffer protons and retain flavin.

Assume equal low-donor efficiency. Limit combined demands on
each RNA to the existing NADPH hazard at 0.25 U DUS1L and 1 U
donor. This is an illustrative shared throughput bound, with
no inferred donor preference. At matched DTWD1 arrival compare
NADH oxidation by LDH4 and delivery to YARS1. Sum both first
extents and both second extents for reduced sites. Each NADH
transfer makes one NAD+.
"""
from cellmodel import Component, Quantity, Stock, T
from runs.contributions import l04_dus1l as d
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_turnover import Access


class AlternateDonor(d.Dihydrouridine):
    source = __doc__


parts: tuple[Component, ...] = (
    AlternateDonor(enzyme=d.active, initial=d.initial, single=d.single, mature=d.tyr.free,
                   donor=nadh, spent=nad),
    Access(pool=d.initial, ceiling=2 / T).named("dus1l_first_access"),
    Access(pool=d.single, ceiling=1 / T).named("dus1l_second_access"),
)
start: dict[Stock, Quantity] = {}
