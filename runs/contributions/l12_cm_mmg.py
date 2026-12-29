"""PMC3575658, human cells. CM-MMG supports nucleation at GM130
and AKAP450-positive sites. Keep this CM1-bearing isoform separate
from the EB-facing cohort in l12_camsap2. Test retention of a
recruited gamma ring as the mechanism, without claiming binding order
or a measured change in ring lifetime.

At fixed AKAP450 and gamma compare total Golgi template occupancy
and soluble tubulin for IFT74. Retained counts one GM130, one AKAP450,
one CM-MMG and fourteen gamma equivalents. Each recruited ring is
active in only one state at a time. No extra activation multiplier.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, reads_amount
from runs.contributions.l02_akap9 import loaded, soluble, polymer, capture
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CmRetention(BAF45Binding):
    source = (
        "Use one accessible CM-MMG per ring as a closed pulse. "
        "Borrow GM130 complex 1/(U T) capture and 2 T dwell. "
        "Assume release precedes ring departure."
    )


class RetainedTemplate(Component):
    source = "Keep the l02_akap9 BRSK1 polymerization coefficient per gamma equivalent."
    ring: Stock = reads_amount(U)
    dimers: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    grow = flow(source=dimers, target=lattice, rate=capture.gain * 14 * ring * dimers, publish_total=True)


cm = cell.stock(cytosol, "golgi_available_cm_mmg", U)
held = cell.stock(cytosol, "gm130_akap450_cm_mmg_gamma_ring", U)
parts: tuple[Component, ...] = (
    Access(pool=loaded).named("akap450_template_access"),
    CmRetention(scaffold=loaded, partner=cm, assembled=held),
    RetainedTemplate(ring=held, dimers=soluble, lattice=polymer),
)
start: dict[Stock, Quantity] = {cm: 0 * U, held: 0 * U}
