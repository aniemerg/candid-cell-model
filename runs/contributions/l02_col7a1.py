"""Extracellular anchoring fibril maturation shares BMP1 with pro-LOX.

Reactome R-HSA-2214330 counts six NC2 fragments per antiparallel
dimer of COL7A1 trimers. PMID 11986329 demonstrates human procollagen
VII processing by BMP1 and alternative tolloid proteases. Follow only
the BMP1-dependent cohort and start from aligned dimers. Mature counts
eligible dimers, without assuming complete fibril assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pcolce2 import bmp1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DimerProcessing(Component):
    source = (
        "Assume committed processing of one dimer per bound BMP1. "
        "Borrow 1/(U T) association from pro-LOX and allow mean 1 T "
        "per cleavage in a pooled six-cut residence. Processivity and "
        "protection of occupied protease from turnover are illustrative."
    )
    protease: Stock = reads_amount(U)
    aligned: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter((1 / 6) / T, nonnegative=True)
    bind = cycle(rate=association * aligned * protease,
                 per_cycle=[move(1, aligned, occupied), spend(1, protease)])
    finish = cycle(rate=turnover * occupied,
                   per_cycle=[move(1, occupied, mature), form(1, protease), form(6, fragment)],
                   publish_extent=True)


aligned = cell.stock(cytosol, "extracellular_procollagen_vii_dimer", U)
occupied = cell.stock(cytosol, "extracellular_bmp1_procollagen_vii", U)
mature = cell.stock(cytosol, "extracellular_collagen_vii_dimer", U)
fragment = cell.stock(cytosol, "extracellular_col7a1_nc2_fragment", U)
route = DimerProcessing(protease=bmp1, aligned=aligned, occupied=occupied, mature=mature, fragment=fragment)
parts: tuple[Component, ...] = (route,)
# Compare active LOX from equal pro-LOX pulses with and without 0.5 U
# aligned dimers. Count occupied in BMP1 and dimer totals. Six fragments
# per completed dimer leave an otherwise fixed dimer cohort.
start: dict[Stock, Quantity] = {s: 0 * U for s in (aligned, occupied, mature, fragment)}
