"""ABCA5 in a cholesterol-loaded macrophage scenario.

Q8WWZ7 RHEA:39051. PMID 32687853 supports a contribution to
efflux under high cholesterol load. Supply surface ABCA5 only in
that state. Assume ApoA-I-bearing HDL can collect the exposed
tracer. Compare GRAMD1B and ABCG4 flux with the same ORP2 input.
Include both exposed cohorts and the joint HDL cholesterol stock
in the sterol balance. No new HDL particle formation assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_abcg4 as h
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ABCA5Exposure(h.SterolTransfer):
    source = (
        "Borrow ABCG4's 0.5/(U² T) exposure coefficient, 1/(U T) "
        "HDL capture and 2 T residence. Debit one ATP to ADP and Pi "
        "per sterol presented even if capture fails. Buffer H+ and "
        "water. Exact ATP coupling in macrophages is uncertain."
    )


active = cell.stock(cytosol, "active_surface_abca5", U)
exposed = cell.stock(cytosol, "abca5_exposed_cholesterol", U)
transfer = ABCA5Exposure(active=active, membrane=h.surface, exposed=exposed, acceptor=h.hdl,
                         cargo=h.cargo, atp=h.atp_c, adp=h.adp_c, phosphate=h.phosphate_c)
parts: tuple[Component, ...] = (
    transfer,
    synthesis(active, 0 * U / T, source="Initial high-load surface cohort only."),
    degradation(active, 0.05 / T, source="Borrow ABCG4 surface lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, exposed: 0 * U}
