"""One eligible serine per folded fibrillin-1 reporter in the ER lumen.

Preload reporter and ER UDP-glucose. Compare total released reporter
with POGLUT3 transfer enabled and disabled. The reporter competes with
UGGT2 and B3GLCT for donor. Follow four reporter states. Do not merge
this site with the conventional EGF O-glucose xylose-extension pool.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l02_uggt2 import donor, udp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class FibrillinGlucose(Component):
    source = (
        "R03 Q7Z4H8 rows 509143 (EXP), 509149 (IEA). PMID 30127001 "
        "distinguishes the acceptor sites from POGLUT1 sites. PMID "
        "34411563, fibrillin reporter secretion in cultured cells, supports "
        "increased secretion after modification. Hypothesize a POGLUT3-only "
        "reporter. Pool subsequent quality control and export, retaining "
        "basal secretion. Synthetic unit-input transfer and modified release "
        "take one T each. Assume unmodified release takes twice as long. "
        "Share access at up to two initial reporter pools per T."
    )
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    glycosylated: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    basal = parameter(0.5 / T, nonnegative=True)
    enhanced = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(plain, capacity=ceiling * plain, grant=proportional)
    transfer = cycle(
        rate=activity * enzyme * sugar * plain,
        per_cycle=[move(1, sugar, spent), move(1, plain, modified)], publish_extent=True,
    )
    slow = flow(source=plain, target=released, rate=basal * plain)
    fast = flow(source=modified, target=glycosylated, rate=enhanced * modified)


active = cell.stock(cytosol, "er_poglut3", U)
plain = cell.stock(cytosol, "er_fbn1_egf", U)
modified = cell.stock(cytosol, "er_fbn1_egf_glc", U)
released = cell.stock(cytosol, "secreted_fbn1_egf", U)
glycosylated = cell.stock(cytosol, "secreted_fbn1_egf_glc", U)
reaction = FibrillinGlucose(
    enzyme=active, sugar=donor, spent=udp, plain=plain, modified=modified,
    released=released, glycosylated=glycosylated,
)
supply = synthesis(active, 0.1 * U / T, source="Assume sustained delivery balancing loss at 1 U.")
loss = degradation(active, 0.1 / T, source="Assume lifetime ten times modified secretion time.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {
    active: 1 * U, plain: 0 * U, modified: 0 * U, released: 0 * U, glycosylated: 0 * U,
}
