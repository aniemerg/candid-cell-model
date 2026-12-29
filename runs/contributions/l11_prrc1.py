"""At fixed cAMP vary accessible PRRC1. Compare active PKA
availability for PKIG and vesicular SYT12 phosphorylation. Count
one catalytic equivalent per ternary complex, released alpha or
other catalytic pool. Count PRRC1 through both contacts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pkig import resting, active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MysRelease(Component):
    source = (
        "Q96M27 PMID 20018846 HEK293 pulldown, vertebrate Mys "
        "interaction with RIalpha and catalytic release in vitro. "
        "Select an RIalpha-compatible resting PKA pulse with access "
        "to cytosolic or Golgi-associated PRRC1. Count regulatory "
        "contacts per catalytic equivalent. As in l03_pkig free RI "
        "is implicit in a buffered background after dissociation. "
        "Borrow 1 T unit binding and release and 2 T regulatory dwell "
        "from cAMP gate. No obligatory cAMP debit."
    )
    free: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    opening = parameter(1 / T, nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=binding * free * holo, per_cycle=[move(1, free, ternary), spend(1, holo)])
    release = cycle(rate=opening * ternary, per_cycle=[move(1, ternary, retained), form(1, catalytic)],
                    publish_extent=True)
    reset = flow(source=retained, target=free, rate=escape * retained)


free, ternary, retained = states = tuple(cell.stock(cytosol, name, U) for name in (
    "accessible_prrc1", "prrc1_prkar1a_prkaca", "prrc1_prkar1a",
))
parts: tuple[Component, ...] = (
    MysRelease(free=free, holo=resting, ternary=ternary, retained=retained, catalytic=active),
    Access(pool=free).named("prrc1_access"),
    synthesis(free, 0 * U / T, source="Optional PRRC1 pulse."),
    degradation(free, 0.05 / T, source="Borrow resting PKA 20 T lifetime. Hepatocyte totals "
                "84.203/124.394 h (PMID 29449567 row 3674) lack an accessible fraction and T mapping."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
