"""RHOQ-GTP binds GOPC-held CFTR and returns it to the surface.

The switch is now taken from the Golgi-associated vesicle pool that
l11b_rhoq_golgi declares, and a completed delivery releases it into the
surface pool, so one round trip carries RHOQ from the juxtanuclear CAL
compartment to the plasma membrane with its channel.

With endocytosed CFTR held on GOPC vary surface RHOQ-GTP and compare
channels sent on by STX6 toward lysosomes with channels back at the
surface, chloride exchange there, and RHOQ-GTP left for the exocyst
and its BORG and PAR6 partners. Each complex holds one RHOQ-GTP, one
GOPC and one channel, and the LMTK2 mark is kept. RHOQ keeps its GTP
while bound. Silent without RHOQ-GTP. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_rhoq import active as rhoq_gtp
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gopc import free as gopc, routes
from runs.contributions.l11_lmtk2 import marked, surface
from runs.contributions.l11b_rhoq_golgi import golgi as golgi_rhoq_gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Tc10CalBinding(SkaPairing):
    source = (
        "R-HSA-5627072 P17081 with Q9HD26 and P13569. PMID 11162552 "
        "GTP-bound TC10 binds the coiled-coil region of PIST, the "
        "same protein as GOPC or CAL. PMID 15546864 active TC10 raises "
        "surface CFTR and blocks its CAL-dependent lysosomal loss in "
        "cultured cells. One RHOQ-GTP per GOPC:CFTR, competing with "
        "STX6 for the same pair. Borrow the 1/(U T) encounter and 2 T "
        "escape of the CAL steps in l11_gopc. The switch comes from the "
        "Golgi-associated vesicle pool of l11b_rhoq_golgi, not the "
        "surface pool: PMID 15546864 places this binding in the "
        "juxtanuclear region where CAL sits before redistribution, and "
        "R-HSA-9018836 names that compartment. Escape returns it there; "
        "only a completed delivery leaves it at the surface."
    )


class Tc10CalReturn(Component):
    source = (
        "R-HSA-5627071. PMID 15546864 TC10 moves CAL toward the plasma membrane. "
        "Assume 1 T delivery of the held channel to the surface, the "
        "scale of STX6 sorting in l11_gopc, returning GOPC and "
        "RHOQ-GTP. Carrier and SNARE use on this return are lumped."
    )
    held: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    deliver = cycle(rate=transit * held,
                    per_cycle=[move(1, held, channel), form(1, adaptor), form(1, switch)],
                    publish_extent=True)


_surface = {"cftr": surface, "cftr_lmtk2": marked}
held = {name: cell.stock(cytosol, "rhoq_gtp_gopc_" + name, U) for name, *_ in routes}
parts: tuple[Component, ...] = tuple(
    part for name, _, bound, *_ in routes for part in (
        Tc10CalBinding(first=bound, second=golgi_rhoq_gtp,
                       pair=held[name]).named("l11b_rhoq_gopc_" + name),
        # Escape back to GOPC:CFTR and surface return both draw on the held complex.
        Access(pool=held[name]).named("l11b_rhoq_gopc_" + name + "_access"),
        Tc10CalReturn(held=held[name], channel=_surface[name], adaptor=gopc,
                      switch=rhoq_gtp).named("l11b_rhoq_gopc_" + name + "_return"),
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in held.values()}
