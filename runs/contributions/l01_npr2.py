"""Compare cGMP formation and eIF2 reloading with matched GTP and
variable CNP. Count each occupied dimer once toward receptor and peptide
totals. One GTP yields one cGMP and PPi. ATP occupancy is reversible
and approximated at rapid equilibrium in the low receptor limit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, cgmp
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CnpCyclase(Component):
    source = (
        "P20594 RHEA:13665. PMID 22949736 GC-B membrane assays support "
        "ATP lowering apparent GTP Km upon peptide binding. Model only "
        "stimulated flux from competent phosphorylated dimers, with one "
        "effective CNP contact. Assume ATP and GTP compete at equal 1 U "
        "allosteric scales, at most halving a synthetic 1 U Km. Borrow "
        "the 0.5/T unit-donor soluble cyclase rate without ATP. Approximate "
        "binding and release on the same unit-pool timescale."
    )
    free: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    pyrophosphate: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(1 * U, within=(0.001, 1000))
    half = parameter(1 * U, within=(0.001, 1000))
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    bind = cycle(rate=capture * free * peptide,
                 per_cycle=[move(1, free, occupied), spend(1, peptide)])
    leave = cycle(rate=release * occupied,
                  per_cycle=[move(1, occupied, free), form(1, peptide)])
    _effective = km / (1 + atp / (half + atp + gtp))
    cyclize = cycle(rate=turnover * occupied * gtp / (_effective + gtp),
                    per_cycle=[move(1, gtp, cyclic), form(1, pyrophosphate)], publish_extent=True)


free = cell.stock(cytosol, "surface_npr2_dimers", U)
peptide = cell.stock(cytosol, "outside_cnp", U)
occupied = cell.stock(cytosol, "cnp_npr2", U)
parts: tuple[Component, ...] = (
    CnpCyclase(free=free, peptide=peptide, occupied=occupied, atp=atp_c,
               gtp=gtp, cyclic=cgmp, pyrophosphate=ppi),
    synthesis(free, 0 * U / T, source="Optional mature NPR2 pulse indexed at cytosolic surface."),
    degradation(free, 0.1 / T, source="Borrow soluble cyclase 10 T lifetime before binding."),
    # CNP is drawn by NPR2 here and by the NPR3 clearance route in l06_npr3.
    # Its one policy sits here with its owner.
    Access(pool=peptide).named("outside_cnp_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, peptide: 0 * U, occupied: 0 * U}
