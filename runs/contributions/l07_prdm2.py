"""Couple the RIZ1 H3K9me1 branch to PR-Set7 partner availability.

Q13029 RHEA:10024. PMC3973283 identifies a direct PR-Set7 interaction
and an H3K9me1 contribution of RIZ1. Count PR-domain-containing RIZ1,
excluding the shorter product. Assume one partner of each type and
restrict this increment in K9 writing to assembled enzyme. Let SETD8
retain H4K20 activity either free or assembled. No required order or
within-nucleosome correlation inferred from the two marginal pools.

Add 0.25 U eligible K20me0 from the three H4 units outside l07_l3mbtl1's
initial marked subset. Vary RIZ1 at fixed SETD8. New H4K20me1 can
enter L3MBTL1 bridges, while K9me1 enters the GLP reader pool instead
of SAGA acetylation. Count two H4 positions per bridge. Each mark
charges one SAM and releases one SAH.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_kdm3a import me1
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_l3mbtl1 import h4k20me1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_saga import k9_free
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class RIZ1Recruitment(BAF45Binding):
    source = "PMC3973283. Assume 1/(U T) association and 2 T mean residence."


class PairedWriters(Component):
    source = "PMC3973283. Borrow KMT2A 0.3/(U² T) for both transfers at low occupancy."
    free: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    k9: Stock = reads_amount(U)
    k9me: Stock = reads_amount(U)
    k20: Stock = reads_amount(U)
    k20me: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    third = parameter(0.3 / (U * U * T), nonnegative=True)
    fourth = parameter(0.3 / (U * U * T), nonnegative=True)
    h3 = cycle(rate=third * paired * k9 * donor,
               per_cycle=[move(1, k9, k9me), move(1, donor, spent)], publish_extent=True)
    h4 = cycle(rate=fourth * (free + paired) * k20 * donor,
               per_cycle=[move(1, k20, k20me), move(1, donor, spent)], publish_extent=True)


riz1 = cell.stock(nucleus, "free_riz1", U)
setd8 = cell.stock(nucleus, "free_setd8", U)
paired = cell.stock(nucleus, "setd8_riz1", U)
k20 = cell.stock(nucleus, "available_h4k20me0", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (riz1, setd8, paired, k20)}
parts: tuple[Component, ...] = (
    RIZ1Recruitment(scaffold=setd8, partner=riz1, assembled=paired),
    PairedWriters(free=setd8, paired=paired, k9=k9_free, k9me=me1,
                  k20=k20, k20me=h4k20me1, donor=sam, spent=sah),
)
for protein in (riz1, setd8):
    parts += (
        RemodelerAccess(pool=protein).named("access_" + protein.key.replace(".", "_")),
        synthesis(protein, 0 * U / T, source="Optional pulse of available nuclear enzyme."),
        degradation(protein, 0.05 / T, source="Assume 20 T mean lifetime outside the pair."),
    )
