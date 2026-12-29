"""P62328. PMID 1627561 reports platelet actin binding 1:1 with
Kd 0.4-0.7 micromolar. PMC4217450 supports transient ternary
profilin-actin-thymosin contacts. Use PFN1 returned by XPO6 and
track the cytosolic PFN1:ACTB state irrespective of origin. Assume
ATP-actin and rapid nucleotide replenishment outside this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_tmsb4y import ThymosinBuffer
from runs.contributions.l01_xpo6 import free as profilin, delivered
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_capg import vacant
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class ThymosinCapture(ThymosinBuffer):
    source = (
        "Match the existing 1/(U T) and 0.5/T Y-paralog approximation "
        "for comparison without mapping micromolar to U."
    )


class ProfilinExchange(Component):
    source = (
        "Collapse ternary contact to symmetric exchange at 1/(U T), "
        "assuming equal effective affinities. XPO6 owns cytosolic "
        "PFN1:ACTB dissociation. Match free monomer barbed-end "
        "extension at 0.6/T per unit polymer and vacant end."
    )
    thymosin: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    growth = parameter(0.6 / (U * U * T), nonnegative=True)
    handoff = cycle(rate=exchange * reserve * reader,
                    per_cycle=[move(1, reserve, loaded), spend(1, reader), form(1, thymosin)])
    recover = cycle(rate=exchange * loaded * thymosin,
                    per_cycle=[move(1, loaded, reserve), spend(1, thymosin), form(1, reader)])
    extend = cycle(rate=growth * loaded * ends * polymer,
                   per_cycle=[move(1, loaded, polymer), form(1, reader)], publish_extent=True)


free = cell.stock(cytosol, "available_tmsb4x", U)
held = cell.stock(cytosol, "tmsb4x_actb", U)
parts: tuple[Component, ...] = (
    ThymosinCapture(monomer=actb_protein, binder=free, complex_pool=held),
    ProfilinExchange(thymosin=free, reserve=held, reader=profilin, loaded=delivered,
                     ends=vacant, polymer=filament),
    Access(pool=free).named("tmsb4x_access"),
    Access(pool=held).named("tmsb4x_actb_access"),
    Access(pool=delivered).named("cytosolic_pfn1_actb_access"),
)
# Compare end growth across free PFN1 inputs at equal reserve.
# Count one ACTB in either complex and one PFN1 per loaded site.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
