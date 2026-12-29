"""Q9NUH8 TMEM14B. The step to progenitor proliferation is IQGAP1.

PMID 29033352 (human fetal cortex cells and expression in mouse
progenitors, GO:0061351 IDA): primate-specific TMEM14B marks basal
radial glia, binds IQGAP1 and promotes its phosphorylation and
nuclear translocation, which favours G1/S entry. The kinase, the
site count and all rates are not given.

Coded here: membrane TMEM14B holds one free IQGAP1 from the pool
that nephrin, Rac1, calmodulin, SASH1 and AKAP79 contacts share in
this cell. One ATP is spent on an effective phosphate and the
marked IQGAP1 enters the nucleus, releasing TMEM14B. It returns
slowly with the phosphate removed. The second mechanism is IQGAP1
supply: while TMEM14B is expressed, a share of IQGAP1 cycles through
the nucleus and is missing from those cortical scaffolds.

The nuclear target that advances G1/S is not identified in the
source, so nuclear phospho-IQGAP1 is left as a published quantity
with no consumer. Its effect is unknown here, not zero. TMEM14B
arrival is conditional at zero. Count IQGAP1 across the existing
forms plus held and nuclear, and one phosphate per nuclear entry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l05_iqgap1 import free as iqgap1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Tmem14bHold(SkaPairing):
    source = "Assumed. One IQGAP1 per TMEM14B, unit encounter and 2 T residence."


class NuclearRelay(Component):
    source = (
        "PMID 29033352. Lump an unidentified kinase and import into "
        "one step at 1/T with a 1 U ATP half-response and one ATP "
        "per IQGAP1. Assume a 10 T nuclear stay before phosphate "
        "removal and return. All four numbers are assumed."
    )
    held: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    marking = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    reset = parameter(0.1 / T, nonnegative=True)
    send = cycle(rate=marking * held * atp / (half + atp),
                 per_cycle=[move(1, held, nuclear), form(1, scaffold), move(1, atp, adp)],
                 publish_extent=True)
    back = cycle(rate=reset * nuclear,
                 per_cycle=[move(1, nuclear, cytosolic), form(1, phosphate)])


tmem14b, held = cell.stock(cytosol, "membrane_tmem14b", U), cell.stock(cytosol, "tmem14b_iqgap1", U)
nuclear = cell.stock(nucleus, "nuclear_phospho_iqgap1", U)
parts: tuple[Component, ...] = (
    Access(pool=tmem14b).named("l02_tmem14b_access"),
    Access(pool=held).named("l02_tmem14b_iqgap1_access"),
    Tmem14bHold(first=iqgap1, second=tmem14b, pair=held).named("l02_tmem14b_iqgap1_hold"),
    NuclearRelay(held=held, scaffold=tmem14b, nuclear=nuclear, cytosolic=iqgap1,
                 atp=atp_c, adp=adp_c, phosphate=phosphate_c).named("l02_tmem14b_nuclear_relay"),
    synthesis(tmem14b, 0 * U / T, source="Conditional expression in basal radial glia."),
    degradation(tmem14b, 0.05 / T, source="Assume a 20 T free membrane lifetime."),
)
start: dict[Stock, Quantity] = {tmem14b: 0 * U, held: 0 * U, nuclear: 0 * U}
