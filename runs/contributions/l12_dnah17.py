"""PMID 31178125 and doi:10.1371/journal.pgen.1009306 support
human sperm flagellar outer arms with DNAH8 and DNAH17 and the
DNAI1/2 intermediate chains. Select a spermatid assembly interval
with airway heavy-chain inputs absent. Stop at a cytosolic core,
before unassigned light chain composition and transport.

Compare free DNAI1:DNAI2 and core occupancy across DNAH17 pulses
at fixed DNAH8. Count one of each heavy chain per pair and core,
one of each intermediate chain only in core. No prediction of
motility. Pairing order and reversibility are model assumptions.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_shulin import accessory
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FlagellarAssembly(BAF45Binding):
    source = (
        "Resolve heavy pairing first using one folded chain of each "
        "type. Borrow 1/(U T) unit encounters from airway assembly "
        "and assume 2 T pair and 4 T complete core residence."
    )


eight, seventeen, pair, core = states = tuple(cell.stock(cytosol, name, U) for name in (
    "folded_dnah8", "folded_dnah17", "flagellar_dnah8_dnah17", "flagellar_dnah8_dnah17_dnai1_dnai2",
))
parts: tuple[Component, ...] = (
    FlagellarAssembly(scaffold=eight, partner=seventeen, assembled=pair).named("flagellar_heavy_pair"),
    FlagellarAssembly(scaffold=pair, partner=accessory, assembled=core,
                      release=0.25 / T).named("flagellar_intermediate_capture"),
    Access(pool=pair).named("flagellar_heavy_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
