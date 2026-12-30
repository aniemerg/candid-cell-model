"""Q6ZTW0, PMID 34782749 supports PCM1 association and
doi:10.1038/s41467-026-73195-w places TPGS1 at satellites and in
holo-TPGC. Model one optional satellite route. No direct binding
or universal assembly requirement inferred. Replace one supplied
l12_tpgs2.partners by one TPGS1 and one four-part complement.
Compare C2CD3 localization and active TTLL1 at limiting PCM1.
Each captured factor withholds one PCM1 site until escape or handoff.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_c2cd3_capture import slots
from runs.contributions.l12_tpgs2 import partners
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SatelliteHandoff(Component):
    source = (
        "Assume competition for a shared satellite position and "
        "release upon local capture of a TTLL1, NICN1, TBC1D19 "
        "and KIAA1841 set. Borrow 1/(U T) association and 0.5/T "
        "escape from the TPGS2 arm. No change to catalytic rate."
    )
    free: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * free * site, per_cycle=[move(1, free, bound), spend(1, site)])
    leave = cycle(rate=off * bound, per_cycle=[move(1, bound, free), form(1, site)])
    deliver = cycle(rate=on * bound * rest,
                    per_cycle=[move(1, bound, ready), form(1, site), spend(1, rest)],
                    publish_extent=True)


free, bound, rest = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("free_tpgs1", "pcm1_tpgs1", "ttll1_nicn1_tbc1d19_kiaa1841_set")
)
parts: tuple[Component, ...] = (
    SatelliteHandoff(free=free, site=slots, bound=bound, rest=rest, ready=partners),
    Access(pool=free).named("tpgs1_access"),
    Access(pool=bound).named("pcm1_tpgs1_access"),
    synthesis(free, 0 * U / T, source="Optional free TPGS1 supply."),
    degradation(free, 0.05 / T, source="Match free TPGS2 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# TPGS1 (UniProt Q6ZTW0, GO:0030674) supplies the cytosol pool read by SatelliteHandoff.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "TPGS1", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
