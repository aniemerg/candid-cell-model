"""Q5XXA6 RHEA:29823. PMID 25201006, thyroid follicular apical
localization and calcium-dependent iodide loss in rat FRTL-5 cells.
Extrapolate to a human thyroid episode. Resolve the anion pathway,
including chloride, independently of pendrin's obligate exchange.

At equal NIS and pendrin pulses vary cytosolic calcium. Track the
pendrin exchange extent and follicular iodide. Channel movement
conserves each halide across this membrane but couples neither to
a fixed counterion. Neglect voltage and halide competition.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l08_cln7 import iodide
from runs.contributions.l08_pendrin import lumen_cl, lumen_i
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThyroidHalides(Component):
    source = (
        "Assume rapid cooperative calcium gating with 0.5 U midpoint, "
        "no calcium sequestration and equal effective volumes. Assume "
        "0.45/T passage at 1 U open pores for both anions, matching "
        "the pendrin reference scale without fitting selectivity."
    )
    pores: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ii: Stock = reads_amount(U)
    io: Stock = reads_amount(U)
    half = parameter(0.5 * U, within=(0.001, 1000))
    permeability = parameter(0.45 / (U * T), nonnegative=True)
    _rate = permeability * pores * ca * ca / (half * half + ca * ca)
    cl_exit = flow(source=ci, target=co, rate=_rate * ci, publish_total=True)
    cl_entry = flow(source=co, target=ci, rate=_rate * co, publish_total=True)
    i_exit = flow(source=ii, target=io, rate=_rate * ii, publish_total=True)
    i_entry = flow(source=io, target=ii, rate=_rate * io, publish_total=True)


active = cell.stock(cytosol, "thyroid_surface_ano1_pores", U)
route = ThyroidHalides(pores=active, ca=calcium, ci=chloride_in, co=lumen_cl, ii=iodide, io=lumen_i)
parts: tuple[Component, ...] = (
    route, Access(pool=lumen_cl).named("follicular_chloride_access"),
    Access(pool=lumen_i).named("follicular_iodide_access"),
    # The surface pore pool is now spent by the retrieval below and by
    # CLCA4 capture in l08_clca4_ano1, the regulation role the event
    # assigns, so the two draws need one published split. Declared here
    # with the stock; no import of that module is added.
    Access(pool=active).named("thyroid_surface_ano1_access"),
    synthesis(active, 0 * U / T, source="Optional follicular channel pulse."),
    degradation(active, 0.1 / T, source="Assume pendrin-like 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
