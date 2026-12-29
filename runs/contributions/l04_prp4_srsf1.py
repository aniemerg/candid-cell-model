"""Q13523, PMID 11418604. Human PRP4K phosphorylates SRSF1
and the proteins colocalize in HeLa S3 nuclear speckles. Use an
optional nuclear substrate input separate from cytosolic SRPK3.
Assume one effective phosphate yields a CLK1-eligible intermediate
as in l04_srpk3. Site equivalence remains unresolved. Require CLK1
for full enhancer engagement. At matched CLK1 and U1 input vary
nuclear substrate and follow enhancer binding and PRP4K available
to loose tri-snRNPs. Include held in both protein totals. Transfer
one ATP phosphate per priming, retaining it on downstream SRSF1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_srpk3 as sr, l04_u46 as tri
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Prp4Priming(Component):
    source = "Split SRPK3 unit-input delay into 0.5 T encounter and 0.5 T transfer at unit ATP."
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    chemistry = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * kinase * substrate, per_cycle=[move(1, substrate, held), spend(1, kinase)])
    transfer = cycle(rate=chemistry * held * atp,
                     per_cycle=[move(1, held, primed), form(1, kinase), move(1, atp, adp)],
                     publish_extent=True)


substrate = cell.stock(nucleus, "unprimed_nuclear_srsf1", U)
held = cell.stock(nucleus, "prp4k_srsf1", U)
parts: tuple[Component, ...] = (
    Access(pool=tri.kinase).named("prp4k_free_access"),
    Prp4Priming(kinase=tri.kinase, substrate=substrate, held=held, primed=sr.primed,
                atp=tri.atp_c, adp=tri.adp_c),
)
start: dict[Stock, Quantity] = {substrate: 0 * U, held: 0 * U}
