"""Luminal hexose phosphate redox, alternative cofactor sensitivity only.

Human-GEM 2.2.0 MAR08653 assigns reversible NAD(H) use to H6PD.
PMID 12831846 supports lactone hydrolysis in mouse liver but reports
NADP and deamino-NADP for G6P. PMC1148109 distinguishes glucose:NAD
from G6P:NADP in liver microsomes. Thus keep G6P:NAD off pending direct
human evidence. Its switch affects both directions equally.

At unit coupling, G6P can compete with HSD17B2 for luminal NAD. Lactone
plus NADH can return G6P to G6PC1 unless ring opening captures it first.
Each event conserves G6P + lactone + gluconate and NAD + NADH separately.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l08_hsd11b1 import h6pd, gluconate
from runs.contributions.l10_adpgk import g6p
from runs.contributions.l11_hsd17b2 import nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlternativeH6PD(Component):
    source = (
        "Reuse l08 H6PD abundance, turnover and illustrative unit-input oxidation "
        "scale. Assume symmetric dilute rates at buffered pH and unit-stock "
        "hydrolysis in 1 T with buffered water. No NADP(H) conversion here."
    )
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ox: Stock = reads_amount(U)
    red: Stock = reads_amount(U)
    coupling = parameter(0, within=(0, 1))
    redox = parameter(1 / (U * U * T), nonnegative=True)
    opening = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(ring, capacity=ceiling * ring, grant=proportional)
    oxidize = cycle(rate=coupling * redox * enzyme * sugar * ox,
                    per_cycle=[move(1, sugar, ring), move(1, ox, red)], publish_extent=True)
    restore = cycle(rate=coupling * redox * enzyme * ring * red,
                    per_cycle=[move(1, ring, sugar), move(1, red, ox)], publish_extent=True)
    hydrolyze = cycle(rate=opening * enzyme * ring,
                      per_cycle=[move(1, ring, opened)], publish_extent=True)


lactone = cell.stock(cytosol, "er_6_phosphogluconolactone", U)
route = AlternativeH6PD(enzyme=h6pd, sugar=g6p, ring=lactone, opened=gluconate, ox=nad, red=nadh)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {lactone: 0 * U}
