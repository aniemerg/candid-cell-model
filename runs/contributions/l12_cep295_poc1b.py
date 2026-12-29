"""PMID 27185865: proximal CEP295 supports distal POC1B recruitment
during human procentriole elongation. Use current-cycle open sites
distinct from l12_cep295 prior walls. Compare subsequent CPLANE
positioning at fixed material with limiting free CEP295. Count one
CEP295 in occupied or resident, one wall in occupied and one POC1B
and wall in built after completion. Resident tracks scaffold only.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_ccdc15 import material, vacant, built
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cep295 import scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NascentWall(SkaPairing):
    source = (
        "Borrow prior-wall CEP295 recruitment 1/(U T) and 2 T "
        "residence. Treat a captured wall as protected from closure "
        "until release or incorporation. Use with CEP44 preload absent."
    )


class DistalAssembly(Component):
    source = (
        "Assume one distal opportunity per proximal set. Other factors "
        "including endogenous CEP44 permissive, no direct CEP295-POC1B "
        "contact inferred. Match CEP44 0.5/(U T) incorporation."
    )
    occupied: Stock = reads_amount(U)
    poc: Stock = reads_amount(U)
    built: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    rate = parameter(0.5 / (U * T), nonnegative=True)
    extend = cycle(rate=rate * occupied * poc, publish_extent=True,
                   per_cycle=[move(1, occupied, built), spend(1, poc), form(1, resident)])


occupied = cell.stock(cytosol, "cep295_nascent_wall", U)
resident = cell.stock(cytosol, "retained_daughter_cep295", U)
parts: tuple[Component, ...] = (
    Access(pool=scaffold).named("cep295_sets_access"),
    Access(pool=occupied).named("cep295_nascent_access"),
    NascentWall(first=vacant, second=scaffold, pair=occupied),
    DistalAssembly(occupied=occupied, poc=material, built=built, resident=resident),
)
start: dict[Stock, Quantity] = {occupied: 0 * U, resident: 0 * U}
