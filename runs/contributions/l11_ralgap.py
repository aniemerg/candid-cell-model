"""Insulin-sensitive RalA reset in an optional adipocyte context.

R-HSA-2255342 exchange is already supplied by l08_ralgps1. With a RalA
pulse, adding this GAP restores substrate for repeated exchange at the
expense of RalA-GTP available to support exocyst tethering. Compare GLUT4
arrival with identical insulin and retained cargo. Active plus inactive
RalA stays fixed. Count one phosphate per additional GTP hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l06_insr import active as signal
from runs.contributions.l08_ralgps1 import active, inactive
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RalReset(Component):
    source = (
        "PMID 21148297 adipocyte RGC1:RGC2 (AS250) GAP inhibition via "
        "Akt2. PMID 17765682 RalA-dependent GLUT4 trafficking. Assume "
        "fast downstream signaling with half GAP availability at 0.5 U "
        "surface active INSR, half the receptor cohort. No direct INSR "
        "binding implied. At 1 U uninhibited GAP match the 0.5/T unit "
        "GTP exchange hazard with default RalGPS1. Preserve intrinsic "
        "0.25/T reset and allocate their combined reference demand."
    )
    receptor: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    rate_constant = parameter(0.5 / (U * T), nonnegative=True)
    ceiling = parameter(0.75 / T, nonnegative=True)
    access = share(loaded, capacity=ceiling * loaded, grant=proportional)
    _available = gap * (0.5 * U) / (receptor + 0.5 * U)
    hydrolyze = cycle(rate=rate_constant * _available * loaded,
                      per_cycle=[move(1, loaded, spent), form(1, pi)], publish_extent=True)


gap = cell.stock(cytosol, "assembled_ralgapb_ralgapa2", U)
reset = RalReset(receptor=signal, gap=gap, loaded=active, spent=inactive, pi=phosphate_c)
supply = synthesis(gap, 0 * U / T, source="Supply assembled GAP only with a selected RalA pulse.")
loss = degradation(gap, 0.1 / T, source="Borrow RalGPS1 mean lifetime of 10 T.")
parts: tuple[Component, ...] = (reset, supply, loss)
start: dict[Stock, Quantity] = {gap: 0 * U}
