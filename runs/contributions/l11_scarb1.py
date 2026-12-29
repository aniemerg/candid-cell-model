"""SCARB1 occupancy couples offered HDL to surface free cholesterol.

Supply sites alongside HDL and vary the side carrying tracer. Binding
competes with PLTP docking and lowers HDL seen by ILDR1 and ABCG4.
Sum surface, ABCG4-exposed and HDL cholesterol with upstream ORP2 input.
Count bound once in both receptor and particle totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_osbpl2 import surface
from runs.contributions.l06_abcg4 import cargo
from runs.contributions.l08_ildr1 import hdl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HdlExchange(Component):
    source = (
        "R-HSA-2197646. PMID 11734569 bidirectional free cholesterol "
        "flux between receptor-expressing cells and lipoproteins. Assume "
        "equal effective capacities and rapid tracer mixing among HDL, "
        "one particle per functional site. No cholesteryl ester uptake. "
        "Borrow PLTP association and 0.5/T ABCG4 turnover at unit "
        "occupied sites. Assume 1 T residence and ceilings of two "
        "unit docking demands and two unit sterol transfer demands."
    )
    free: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    tracer: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    docking_limit = parameter(2 / T, nonnegative=True)
    lipid_limit = parameter(1 / T, nonnegative=True)
    sites = share(particle, capacity=docking_limit * particle, grant=proportional)
    accessible = share(membrane, capacity=lipid_limit * membrane, grant=proportional)
    bind = cycle(rate=binding * free * particle,
                 per_cycle=[move(1, free, bound), spend(1, particle)])
    leave = cycle(rate=release * bound,
                  per_cycle=[move(1, bound, free), form(1, particle)])
    outward = flow(source=membrane, target=tracer, rate=transfer * bound * membrane, publish_total=True)
    inward = flow(source=tracer, target=membrane, rate=transfer * bound * tracer, publish_total=True)


free = cell.stock(cytosol, "surface_scarb1_sites", U)
bound = cell.stock(cytosol, "scarb1_bound_hdl", U)
route = HdlExchange(free=free, particle=hdl, bound=bound, membrane=surface, tracer=cargo)
# Intact release here and disassembly in l08_scarb1_hdl both draw bound HDL.
parts: tuple[Component, ...] = (route, Access(pool=bound).named("scarb1_bound_hdl_access"))
# Stable receptor cohort on the short binding timescale.
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
