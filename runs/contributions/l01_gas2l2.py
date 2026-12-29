"""Q8NHY3 PMID 24706950 stress-fiber guidance and EB dependence.

Compare CLIP170 recruitment and Arp2/3 access with growing interfaces
available. Count each intermediate toward GAS2L2 and polymer ACTB.
Only the final contact holds one EB1 dimer. Treat interfaces as a
localization cue for dilute encounters so existing end maturation
continues and no additional tubulin is allocated.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mapre1 import eb1
from runs.contributions.l12_tuba1b import interface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StressContact(SkaPairing):
    source = "Assume initial ACTB encounter as for GAS2L3, 1/(U T) association and 0.5/T escape."


class EbGuidance(Component):
    source = (
        "PMID 24706950 live imaging and binding assays. Use EB1 as "
        "representative EB. Borrow CLIP170 1 U track half-response "
        "and unit encounter rate with assumed 2 T residence. No "
        "prediction of filament orientation."
    )
    docked: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    eb: Stock = reads_amount(U)
    guided: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    engage = cycle(rate=capture * docked * eb * ends / (1 * U + ends),
                   per_cycle=[move(1, docked, guided), spend(1, eb)], publish_extent=True)
    leave = cycle(rate=escape * guided, per_cycle=[move(1, guided, docked), form(1, eb)])


free, docked, guided = (cell.stock(cytosol, key, U) for key in
    ("free_gas2l2", "gas2l2_actb", "gas2l2_actb_eb1"))
parts: tuple[Component, ...] = (
    StressContact(first=free, second=filament, pair=docked),
    Access(pool=docked).named("gas2l2_actb_access"),
    # Actin docking and Golf-GDP docking (l02_a2a_gas2l2) both draw on free GAS2L2.
    Access(pool=free).named("free_gas2l2_access"),
    EbGuidance(docked=docked, ends=interface, eb=eb1, guided=guided),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, docked, guided)}
