"""EGFR can enter AP2 necks through a transient Src-TOM1L1 bridge.

At fixed EGFR activation vary pit Src and compare Cbl access and GTP
use. Complex, captured and entered each hold TOM1L1 and activated
EGFR with one phosphate on each protein. Captured adds one neck.
After release, retain receptor phosphorylation in the endosomal pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_kiaa0319 as pit
from runs.contributions.l09_egf import receptor, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ap2b1 import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TransientBridge(Component):
    source = (
        "O75674 PMID 19798056 EGF-dependent Src family phosphorylation "
        "and GRB2/Shc bridging to active EGFR. Use shared pY1045 as "
        "activated cohort marker, not the adaptor docking residue. "
        "Assume permissive bridging proteins distinct from GRB2-SOS1. "
        "Lump marking and capture at 1/T for unit partners. One "
        "effective TOM1L1 mark, removed by buffered phosphatase on "
        "escape or endosomal release over 2 T."
    )
    kinase: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    entered: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    marking = parameter(1 / (U * U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    engage = cycle(rate=marking * kinase * adaptor * target * atp,
                   per_cycle=[move(1, adaptor, bound), spend(1, target), move(1, atp, adp)])
    abort = cycle(rate=off * bound, per_cycle=[move(1, bound, adaptor), form(1, target), form(1, pi)])
    separate = cycle(rate=off * entered, per_cycle=[move(1, entered, internal), form(1, adaptor), form(1, pi)])


class TomEntry(pit.DirectSelection):
    source = (
        "PMID 19798056 TOM1L1 clathrin heavy-chain interaction. "
        "Borrow KIAA0319 unit neck selection, 2 T escape and single "
        "GTP cost. No direct TOM1L1-mu2 contact required."
    )


free, bound, captured, entered, internal = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_tom1l1", "py_tom1l1_egfr", "tom1l1_egfr_neck", "entered_tom1l1_egfr", "tom1l1_internal_egfr_py1045"))
parts: tuple[Component, ...] = (
    Access(pool=bound).named("tom1l1_capture_or_escape"),
    TransientBridge(kinase=enzyme, adaptor=free, target=receptor, bound=bound, entered=entered,
                    internal=internal, atp=atp_c, adp=adp_c, pi=pit.phosphate_c),
    TomEntry(surface=bound, pit=pit.neck, captured=captured, internal=entered, membrane=pit.bud,
             patch=pit.coated, epsin=pit.membrane, coat=pit.lattice, adaptor=pit.amph, team=pit.dynamin,
             donor=pit.gtp, released=pit.gdp, pi=pit.phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
