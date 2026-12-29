"""Resolve cap accessibility of a stable RPS16 TOP message cohort.

P62249 PMID 34516797 and 23636399 support one RPS16 per SSU.
PMC3227680 Fig 3 uses a TOP RPS16 reporter. PMID 28650797 motivates
the LARP1 cap-blocking hypothesis. Borrow the reversible l05_cap
1:1 encounter law (2/(U T), 0.5/T) for the TOP-binding fraction.
Only unoccupied messages support new starts. Elongation can finish.

Move a fraction of UTP20 incomplete sets here. Assume RPS16 is
counted before UTP20 and eS12, without inferring physical order.
Compare UTP20 recruitment at fixed RPS16 templates across LARP1
pulses. Count each occupied message once and each waiting precursor
in processome and RNA totals. Each loading retains one RPS16.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_utp20 as assembly, translation
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l05_rps3a import Es1Import
from runs.contributions.l05_rps6 import EarlyBodyAssembly
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


message, engaged, new, larp1, occupied = (cell.stock(cytosol, name, U) for name in (
    "rps16_top_mrna", "rps16_ribosomes", "new_rps16", "top_competent_larp1", "larp1_rps16_top",
))
arrived, sets, waiting = (cell.stock(nucleus, name, U) for name in (
    "nucleolar_rps16", "ssu_without_rps16_utp20", "ssu_waiting_rps16",
))
parts: tuple[Component, ...] = (
    CapPartner(cap=message, partner=larp1, occupied=occupied).named("larp1_rps16"),
    Access(pool=larp1).named("larp1_access"),
    synthesis(larp1, 0 * U / T, source="Optional input of cap-binding LARP1."),
    degradation(larp1, 0.05 / T, source="Match 4E-BP3 free lifetime."),
    translation.Translation(message=message, free=translation.free, engaged=engaged, product=new).named("translate_rps16"),
    Es1Import(new=new, arrived=arrived).named("import_rps16"),
    Access(pool=new).named("rps16_access"),
    degradation(new, 0.2 / T, source="Borrow eS1 lifetime without mapping hepatocyte hours."),
    EarlyBodyAssembly(sets=sets, precursor=assembly.l07_sl1.pre_rrna, waiting=waiting, free=arrived,
                      loaded=assembly.waiting).named("rps16_assembly"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, new, larp1, occupied, arrived, sets, waiting)}
