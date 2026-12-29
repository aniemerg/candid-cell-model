"""P24821. PMID 9129232 human epidermal keratinocytes as a
source during repair. Compare talin retention and fibronectin
masking with varying folded trimer delivery. Count 3 chains per
trimer and 6 per hexamer through traffic. After deposition count
chains from either site family including contacts, never their sum.
No inference of wound closure or required receptor coexpression.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_tenascin import site
from runs.contributions.l05_itga9 import site as alpha9
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class MatrixAssembly(Component):
    source = (
        "PMID 9442046 COS-1 trimer intermediates and PMID 7542260 "
        "rapid intracellular assembly. Assume paired trimers before "
        "exit, buffered oxidative folding and 1/T trimer loss at unit "
        "input. One effective COPII slot per assembled cargo, no "
        "specific SEC24 recognition assumed. PMID 9565552 supports "
        "distinct FNIII footprints. Assume full exposure of six of "
        "each on deposition and 2 T for secretion and matrix capture."
    )
    trimer: Stock = reads_amount(U)
    hexamer: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    common: Stock = reads_amount(U)
    distinct: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    delivery = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=pairing * trimer * trimer,
                     per_cycle=[spend(2, trimer), form(1, hexamer)], publish_extent=True)
    expose = cycle(rate=delivery * golgi,
                   per_cycle=[spend(1, golgi), form(6, common), form(6, distinct)], publish_extent=True)


trimer, hexamer, loaded, outbound, golgi = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_tnc_trimer", "er_tnc_hexamer", "copii_tnc_hexamer", "outbound_tnc_hexamer", "golgi_tnc_hexamer",
))
parts: tuple[Component, ...] = (
    MatrixAssembly(trimer=trimer, hexamer=hexamer, golgi=golgi, common=site, distinct=alpha9),
    Budding(cargo=hexamer, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("tnc_export"),
    synthesis(trimer, 0 * U / T, source="Optional folded ER trimer input in a short deposition pulse."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
