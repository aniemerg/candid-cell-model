"""R-HSA-1592314, Whitelock et al. PMID 8626565. Human
endothelial perlecan domain I heparan sulfate binds FGF2, and
stromelysin releases growth factor from immobilized perlecan.
Release into solution does not establish immediate dissociation.
Track a ligand-bearing fragment set before free FGF2 reappears.
Compare the surface HS cohort of HPSE with the same ligand input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_hspg2 import perlecan
from runs.contributions.l05_hpse import fgf2
from runs.contributions.l09_mmp3 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PerlecanReservoir(Component):
    source = (
        "Assume one accessible FGF2 site per core. Borrow surface "
        "HS capture and 2 T residence for matrix and soluble forms. "
        "Assume low-substrate core cleavage 0.1/(U T) like MMP3 "
        "on decorin, with retained enzyme and buffered water."
    )
    core: Stock = reads_amount(U)
    growth: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    cleavage = parameter(0.1 / (U * T), nonnegative=True)
    capture = cycle(rate=association * growth * core,
                    per_cycle=[move(1, core, occupied), spend(1, growth)])
    release = cycle(rate=escape * occupied,
                    per_cycle=[move(1, occupied, core), form(1, growth)])
    cut = cycle(rate=cleavage * enzyme * core, per_cycle=[move(1, core, fragments)])
    shed = cycle(rate=cleavage * enzyme * occupied, per_cycle=[move(1, occupied, carrier)],
                 publish_extent=True)
    dissociate = cycle(rate=escape * carrier,
                       per_cycle=[move(1, carrier, fragments), form(1, growth)])


occupied = cell.stock(cytosol, "matrix_perlecan_fgf2", U)
carrier = cell.stock(cytosol, "soluble_mmp3_perlecan_fragments_fgf2", U)
fragments = cell.stock(cytosol, "soluble_mmp3_perlecan_fragments", U)
parts: tuple[Component, ...] = (
    PerlecanReservoir(core=perlecan, growth=fgf2, occupied=occupied, enzyme=active,
                      carrier=carrier, fragments=fragments),
    Access(pool=fgf2).named("external_fgf2_access"),
    Access(pool=occupied).named("perlecan_fgf2_access"),
)
# Count all three toward perlecan and only occupied and carrier toward FGF2.
start: dict[Stock, Quantity] = {s: 0 * U for s in (occupied, carrier, fragments)}
