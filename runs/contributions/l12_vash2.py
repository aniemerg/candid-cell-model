"""Q86V25 RHEA:57444. Optional newly polymerized alphaY-beta cohort.

PMID 29146869 supports microtubule detyrosination. The VASH2/SVBP
heterodimer structure (doi:10.1038/s41467-019-11277-8) supports an
active complex with SVBP assisting solubility. Follow only a nascent
lattice segment derived from typed dimers, outside the mixed polymer
pool. No inference about VASH1 exclusion from polymers in general.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l12_vash import intact, incoming, l_tyr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LatticeCleavage(Component):
    source = (
        "Borrow l06_ift74 polymer capture and release scales, with the "
        "same shrinkage hazard before and after tyrosine loss. Assume "
        "a buffered seed, water and tubulin nucleotide. Use a synthetic "
        "1 U half-effect and 0.5/T turnover to match shrinkage at unit "
        "enzyme and substrate. Only disassembled dimers enter TTL."
    )
    complexed: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    tyr: Stock = reads_amount(U)
    capture = parameter(0.5 / T, nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    limit = parameter(1 / T, nonnegative=True)
    access = share(lattice, capacity=limit * lattice, grant=proportional)
    grow = flow(source=intact, target=lattice, rate=capture * intact)
    shrink = flow(source=lattice, target=intact, rate=release * lattice)
    cut = cycle(rate=turnover * complexed * lattice / (half + lattice),
                per_cycle=[move(1, lattice, trimmed), form(1, tyr)], publish_extent=True)
    deliver = flow(source=trimmed, target=cleaved, rate=release * trimmed, publish_total=True)


active = cell.stock(cytosol, "active_svbp_vash2", U)
lattice = cell.stock(cytosol, "nascent_lattice_tyrosinated_dimers", U)
trimmed = cell.stock(cytosol, "nascent_lattice_detyrosinated_dimers", U)
route = LatticeCleavage(complexed=active, intact=intact, lattice=lattice, trimmed=trimmed,
                        cleaved=incoming, tyr=l_tyr)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Pulse of assembled cytosolic heterodimer only."),
    degradation(active, 0.05 / T, source="Borrow SVBP:VASH1 active lifetime of 20 T."),
)
# Compare TTL extent with equal tyrosinated inputs and varying VASH2.
# Cut extent equals trimmed increment plus deliveries to incoming.
start: dict[Stock, Quantity] = {active: 0 * U, lattice: 0 * U, trimmed: 0 * U}
