"""Q16342, PMID 33245768. Human PDCD2 captures nascent uS5.
Uncaptured completions enter the soluble PRMT3 cohort. Escort to
nuclear assembly is one supported route. Select precursors missing
uS5, eS7 and eS27 and insert uS5 first for bookkeeping. Compare
soluble methylation and subsequent eS7 recruitment across PDCD2
pulses. Count captured ribosomes until termination and one PDCD2
from capture through nuclear return. One uS5 remains per particle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l06_rps7 import precursor
from runs.contributions.l09_prmt3 import substrate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Us5Escort(Component):
    source = (
        "Assume capture at 1/(U T), matched completion scale and "
        "1 T each direction with transport machinery buffered. Borrow "
        "eS7 assembly 4/(U T) and release at incorporation."
    )
    translating: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    caught: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    incorporation = parameter(4 / (U * T), nonnegative=True)
    capture = cycle(rate=association * translating * free,
                    per_cycle=[move(1, translating, caught), spend(1, free)])
    finish = cycle(rate=completion * caught,
                   per_cycle=[move(1, caught, complexed), form(1, ribosome)])
    enter = flow(source=complexed, target=imported, rate=transit * complexed)
    assemble = cycle(rate=incorporation * imported * vacant,
                     per_cycle=[move(1, vacant, assembled), move(1, imported, released)],
                     publish_extent=True)
    recycle = flow(source=released, target=free, rate=transit * released)


message, busy, free, caught, paired = cyt = tuple(cell.stock(cytosol, name, U) for name in (
    "rps2_template", "rps2_translating", "pdcd2", "pdcd2_rps2_80s", "pdcd2_rps2",
))
imported, vacant, released = nuc = tuple(cell.stock(nucleus, name, U) for name in (
    "pdcd2_rps2", "pre40s_lacking_rps2_rps7_rps27", "pdcd2_released",
))
translation = tr.Translation(message=message, free=tr.free, engaged=busy, product=substrate).named("rps2_translation")
parts: tuple[Component, ...] = (
    translation, Access(pool=busy).named("rps2_cotranslational_access"),
    Access(pool=free).named("pdcd2_free_access"),
    Us5Escort(translating=busy, free=free, caught=caught, ribosome=tr.free, complexed=paired,
              imported=imported, vacant=vacant, assembled=precursor, released=released),
    synthesis(free, 0 * U / T, source="Optional PDCD2 pulse."),
    degradation(free, 0.05 / T, source="Assume 20 T lifetime while free in cytosol."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in cyt + nuc}
