"""R-HSA-5617457. PDB 1B72 supports DNA-bound HOXB1:PBX1.
Mouse genetics PMID 9463349 supports regulation of Hoxb1 by both
paralogs. Test finite co-occupancy opportunities in a conditional
human cohort. Assume matched binding kinetics, rapid nuclear import,
and sequential accounting of pair formation and site occupancy.
Do not infer a stable DNA-free dimer or a feedback strength.

Compare matched HOXA1 and PBX1 with and without HOXB1 templates
for HOXA1 occupancy and free ribosomes. Include one PBX1 in each
pair and each occupied element, and one site per occupied element.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_hoxa1 as first, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


message, inactive, engaged = (
    cell.stock(cytosol, name, U) for name in ("hoxb1_message", "hoxb1_inactive", "hoxb1_ribosomes")
)
free, pair, sites, occupied_a, occupied_b = (
    cell.stock(nucleus, name, U) for name in (
        "available_hoxb1", "hoxb1_pbx1", "hoxb1_enhancer_sites",
        "hoxa1_pbx1_hoxb1_enhancer", "hoxb1_pbx1_hoxb1_enhancer",
    )
)
parts: tuple[Component, ...] = (
    # Match HOXA1 4 T message life, 1/(U T) loading and 1/T completion.
    tr.MessageDecay(message=message, inactive=inactive).named("hoxb1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=free).named("translate_hoxb1"),
    degradation(free, 0.05 / T, source="Borrow HOXA1 lifetime of 20 T."),
    # Match 1/(U T) association and 0.5/T release at both steps.
    CapPartner(cap=free, partner=first.pbx, occupied=pair, association=1 / (U * T)).named("hoxb1_pbx1_pair"),
    Access(pool=free).named("hoxb1_access"),
    Access(pool=first.pair).named("hoxa1_pair_access"),
    Access(pool=pair).named("hoxb1_pair_access"),
    Access(pool=sites).named("hoxb1_enhancer_access"),
    *(CapPartner(cap=sites, partner=partner, occupied=bound,
                 association=1 / (U * T)).named("hoxb1_enhancer_" + name)
      for name, partner, bound in (("a", first.pair, occupied_a), ("b", pair, occupied_b))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (
    message, inactive, engaged, free, pair, sites, occupied_a, occupied_b,
)}
