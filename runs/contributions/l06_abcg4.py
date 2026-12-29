"""Compare HDL availability during a surface cholesterol pulse.

Count ORP2-delivered sterol in surface, exposed and transferred states.
HDL particles remain reusable and transferred cholesterol counts lipid,
not new particles. Follow competing ATP demand and PLTP occupancy.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l03_osbpl2 import surface
from runs.contributions.l08_ildr1 import hdl
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SterolTransfer(Component):
    source = (
        "Q9H172 rows 677049 and 677057 (IEA). PMID 15210959 transfected "
        "293 cells show efflux to HDL-2 and HDL-3. Assume an ATP-dependent "
        "accessible sterol state followed by capture by available HDL, "
        "without requiring direct receptor binding. One ATP per exposed "
        "sterol is a bookkeeping assumption based on GO:0034041. Allow "
        "uncaptured sterol to rejoin the surface without ATP recovery."
    )
    active: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(0.5 / (U * U * T), nonnegative=True)
    acceptance = parameter(1 / (U * T), nonnegative=True)
    relaxation = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(exposed, capacity=ceiling * exposed, grant=proportional)
    expose = cycle(
        rate=turnover * active * membrane * atp,
        per_cycle=[move(1, membrane, exposed), move(1, atp, adp), form(1, phosphate)],
        publish_extent=True,
    )
    capture = flow(source=exposed, target=cargo, rate=acceptance * exposed * acceptor, publish_total=True)
    return_lipid = flow(source=exposed, target=membrane, rate=relaxation * exposed)


active = cell.stock(cytosol, "active_surface_abcg4_complexes", U)
exposed = cell.stock(cytosol, "abcg4_exposed_cholesterol", U)
cargo = cell.stock(cytosol, "hdl_cholesterol_tracer", U)
transfer = SterolTransfer(active=active, membrane=surface, exposed=exposed, acceptor=hdl,
                          cargo=cargo, atp=atp_c, adp=adp_c, phosphate=phosphate_c).named("abcg4_steroltransfer")
parts: tuple[Component, ...] = (
    transfer,
    # SR-BI return in l11_scarb1 and LCAT in l08_lcat both draw HDL free cholesterol.
    Access(pool=cargo).named("hdl_cholesterol_tracer_access"),
    synthesis(active, 0.05 * U / T, source="Assume steady effective assembly and surface delivery."),
    degradation(active, 0.05 / T, source="Borrow ORP2 illustrative 20 T lifetime."),
)
# Match ORP2 unit-input turnover, with capture twice as fast at unit HDL.
start: dict[Stock, Quantity] = {active: 1 * U, exposed: 0 * U, cargo: 0 * U}
