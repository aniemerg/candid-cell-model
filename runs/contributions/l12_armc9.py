"""PMID 32453716 and doi:10.1038/s41594-025-01483-y.
Use the reconstituted ciliary tip context. ARMC9 promotes CSPP1
pausing and TOGARAM1 activity without independent microtubule
binding. No separate effect on mitotic division inferred.

At matched CSPP1 and TOGARAM1 vary ARMC9 and compare extension
and tubulin use. Each scaffold retains one ARMC9 and CSPP1 unit,
each paused and joint state adds a tip and joint adds TOGARAM1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cspp1 import TipContact, SlowAdvance, brake, partner, cilium, tip, cargo, extended
from runs.nuclear_inventory import cell


class AssistedCapture(TipContact):
    source = (
        "Assume a reversible 1:1 scaffold with 2 T residence. "
        "Represent both enhancements by doubled encounter rates "
        "at the tip, leaving slow advance unchanged."
    )


pair, paused, joint = states = tuple(cell.stock(cilium, "armc9_cspp1_" + name, U)
                                    for name in ("pair", "paused", "togaram1"))
free = cell.stock(cilium, "available_armc9", U)
parts: tuple[Component, ...] = (
    Access(pool=brake).named("luminal_cspp1_access"),
    Access(pool=pair).named("armc9_cspp1_access"),
    Access(pool=paused).named("armc9_pause_access"),
    Access(pool=joint).named("armc9_togaram1_access"),
    AssistedCapture(scaffold=free, partner=brake, assembled=pair).named("armc9_cspp1"),
    AssistedCapture(scaffold=tip, partner=pair, assembled=paused,
                    association=2 / (U * T)).named("armc9_pause"),
    AssistedCapture(scaffold=paused, partner=partner, assembled=joint,
                    association=2 / (U * T)).named("armc9_rescue"),
    SlowAdvance(joint=joint, delivered=cargo, finished=extended,
                brake=pair, partner=partner).named("armc9_extension"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, free)}
