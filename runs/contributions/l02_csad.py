"""Q9Y600 785403/6/7 and 785409 (IEA). Track PLP-loaded CSAD.

PMID 32156684, mammalian metabolite and in vitro enzyme work, supports
FMO1 oxygenation of hypotaurine. Model its NADPH route at the cytosolic
ER face with flavin retained. No implicit exchange with matrix taurine.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TaurineProduction(Component):
    source = (
        "One carbon dioxide per decarboxylation. Assume fully coupled "
        "FMO1 with water and protons buffered. Match both low-load rates "
        "at 1 U/T for unit inputs to expose competition for NADPH and O2."
    )
    csad: Stock = reads_amount(U)
    fmo: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    decarb = parameter(1 / (U * T), nonnegative=True)
    oxidation = parameter(1 / (U * U * U * T), nonnegative=True)
    produce = cycle(rate=decarb * csad * substrate,
                    per_cycle=[move(1, substrate, intermediate), form(1, carbon)])
    finish = cycle(rate=oxidation * fmo * intermediate * oxidant * donor,
                   per_cycle=[move(1, intermediate, product), spend(1, oxidant), move(1, donor, spent)],
                   publish_extent=True)


# Declared here, with its 1 U start, so that this file and l10_maoa do not import each other.
oxygen = cell.stock(cytosol, "oxygen", U)
csad, fmo, substrate, intermediate, product = (
    cell.stock(cytosol, name, U) for name in
    ("holo_csad", "active_fmo1", "sulfinoalanine", "hypotaurine", "taurine")
)
route = TaurineProduction(csad=csad, fmo=fmo, substrate=substrate, intermediate=intermediate,
                          product=product, carbon=gas, oxidant=oxygen, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (route,) + tuple(
    part for stock in (csad, fmo)
    for part in (synthesis(stock, 0.1 * U / T, source="Assume balanced holoenzyme delivery at 1 U."),
                 degradation(stock, 0.1 / T, source="Assume active lifetime of 10 T."))
)
start: dict[Stock, Quantity] = {
    oxygen: 1 * U,
    csad: 1 * U, fmo: 1 * U, substrate: 0 * U, intermediate: 0 * U, product: 0 * U,
}
