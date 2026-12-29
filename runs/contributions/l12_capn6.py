"""Q9Y6Q1. PMID 17210638 supports microtubule stabilization.
PMID 21406564, mouse fibroblasts, reports nonproteolytic CAPN6,
GEF-H1 interaction and GEF-H1-dependent Rac1 activation upon CAPN6
loss. Transfer to a conditional human pulse. Represent the downstream
effect as net exchange under permissive RhoA. No direct catalytic
specificity of ARHGEF2 for RAC1 inferred. No proteolysis.

Compare soluble tubulin after KIF2A activity and ARMUS-accessible
Rac1 at matched GEF-H1 with varying CAPN6. Include both protected
states once in polymer and CAPN6, ternary once in GEF-H1. One GDP
displaced per incoming GTP. The existing Rac1 reset remains shared.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_armus import rac
from runs.contributions.l12_kalrn import inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LatticeRetention(Component):
    source = __doc__
    cap: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    # One lattice equivalent per complex. Assume 1 T unit-input
    # encounters and 2 T residence as for Kid. Borrow KALRN exchange
    # scale at high RhoA and ARHGAP18 half-response at 1 U RhoA.
    limit = parameter(2 / T, nonnegative=True)
    sites = share(protected, capacity=limit * protected, grant=proportional)
    factors = share(gef, capacity=limit * gef, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    protect = cycle(rate=bind * cap * polymer,
                    per_cycle=[move(1, polymer, protected), spend(1, cap)])
    expose = cycle(rate=off * protected,
                   per_cycle=[move(1, protected, polymer), form(1, cap)])
    capture = cycle(rate=bind * protected * gef,
                    per_cycle=[move(1, protected, held), spend(1, gef)])
    free = cycle(rate=off * held, per_cycle=[move(1, held, protected), form(1, gef)])
    load = cycle(rate=exchange * gef * inactive * donor * rho / (rho + 1 * U),
                 per_cycle=[move(1, inactive, active), move(1, donor, released)], publish_extent=True)


cap = cell.stock(cytosol, "available_capn6", U)
protected = cell.stock(cytosol, "capn6_lattice", U)
gef = cell.stock(cytosol, "available_arhgef2", U)
held = cell.stock(cytosol, "capn6_lattice_arhgef2", U)
parts: tuple[Component, ...] = (
    LatticeRetention(cap=cap, polymer=polymer, protected=protected, gef=gef, held=held,
                     rho=signal, inactive=inactive, active=rac, donor=gtp, released=gdp).named("capn6_latticeretention"),
    synthesis(gef, 0 * U / T, source="Optional GEF-H1 pulse."),
    degradation(gef, 0.05 / T, source="Assume 20 T free lifetime, ten binding intervals."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cap, protected, gef, held)}
