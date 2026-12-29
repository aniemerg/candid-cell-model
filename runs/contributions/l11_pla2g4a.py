"""Calcium-dependent Golgi cPLA2alpha competes with SGMS1 for PC.

Restrict the pulse to sn-2 arachidonoyl PC, excluding incompatible
acyl inputs. Follow ALOX12 and sphingomyelin production. Count one
lysophosphatidylcholine and one released arachidonate per PC hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l11_alox12 import acid
from runs.contributions.l12_osbp import pc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GolgiHydrolysis(Component):
    source = (
        "Reactome R-HSA-8848484 PMC2878860 Ca-dependent Golgi recruitment "
        "and PMID 16221889 cPLA2alpha arachidonate release. Select the "
        "Ca-sensitive cohort with permissive lipids and buffered water. "
        "Assume rapid nondepleting calcium binding with 1 U midpoint, "
        "maximal recruitment 1/T and 2 T residence. Borrow PNPLA6 "
        "unit hydrolysis scale and assume free access up to 2 pools/T."
    )
    enzyme: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    association = parameter(1 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    bind = flow(source=enzyme, target=recruited, rate=association * enzyme * signal / (1 * U + signal))
    detach = flow(source=recruited, target=enzyme, rate=release * recruited)
    cleave = cycle(rate=activity * recruited * substrate,
                   per_cycle=[move(1, substrate, product), form(1, acid)], publish_extent=True)


free = cell.stock(cytosol, "mobile_pla2g4a", U)
active = cell.stock(cytosol, "golgi_active_pla2g4a", U)
lpc = cell.stock(cytosol, "golgi_1_acyl_lpc", U)
parts: tuple[Component, ...] = (
    GolgiHydrolysis(enzyme=free, recruited=active, signal=calcium, substrate=pc, product=lpc, acid=acid),
    synthesis(free, 0 * U / T, source="Optional arachidonoyl-PC cohort."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime as for LPIN2."),
)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U, lpc: 0 * U}
