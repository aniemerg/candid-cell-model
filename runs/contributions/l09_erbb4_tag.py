"""R-HSA-1253282 (Reactome release 99). Docked WWP1 (Q9H0M0) or ITCH
(Q96J02) ubiquitinates ERBB4 (Q15303) and marks it for degradation.
PMID 19047365 (WWP1, breast cancer lines) and PMID 17463226 (ITCH)
show the modification and lower receptor levels. The event names
neither chain type, site count nor the degradative route, and
the cited work gives no rate. Every coefficient is assumed.

Continue from the docked stocks of l09_erbb4_wwp1. Follow the HECT
order used in l09_numb_itch: one charged UBE2D loads the ligase
cysteine and leaves as free E2, the ligase passes one effective
ubiquitin to the receptor, then lets go. Reactome's product still
holds the ligase. Add its departure so the catalyst is retained.
Unbinding of the docked pair in l09_erbb4_wwp1 is the reuse route
that competes with loading. After loading the pair is committed.

The tagged chain is not returned to free receptor and its route
(endocytosis, lysosome or proteasome) is left to its own step,
which draws on the tagged stock exported here. ERBB4 has no
resupply in l12_nrg3, so tagging is a one-way loss over a pulse.
Free ubiquitin starts at zero in l09_uba6, so no UBE2D is charged
and nothing is tagged until a ubiquitin pulse is supplied.

Compare NRG1 and NRG3 marking and free WWP1 for RUNX2 at fixed
receptor and varied charged UBE2D. Count ERBB4 in free, docked,
thioester, marked, tagged, engaged and phosphorylated stocks, each
ligase also in its thioester and marked stocks, and one ubiquitin
from thioester onward. UBE2D sorting for NOTCH1 sees less donor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_arrdc1 import itch
from runs.contributions.l09_erbb4_wwp1 import itch_docked, wwp1_docked
from runs.contributions.l09_uba1 import charged, e2
from runs.contributions.l09_wwp1 import active as wwp1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Erbb4HectTagging(Component):
    source = (
        "Assumed, borrowed from l09_numb_itch and l09_wwp1: surrogate "
        "UBE2D loading 1/(U T), HECT transfer 1/T and ligase departure "
        "1/T. E2 identity on ERBB4 was not determined. One effective "
        "ubiquitin per chain stands in for an unresolved mark."
    )
    docked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    thioester: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    departure = parameter(1 / T, nonnegative=True)
    load = cycle(rate=loading * docked * donor,
                 per_cycle=[move(1, docked, thioester), move(1, donor, spent)])
    tag = cycle(rate=transfer * thioester, per_cycle=[move(1, thioester, marked)],
                publish_extent=True)
    detach = cycle(rate=departure * marked,
                   per_cycle=[move(1, marked, tagged), form(1, ligase)])


tagged = cell.stock(cytosol, "ub_surface_erbb4", U)
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {tagged: 0 * U}
for label, docked, ligase in (("wwp1", wwp1_docked, wwp1), ("itch", itch_docked, itch)):
    thioester = cell.stock(cytosol, "ub_" + label + "_surface_erbb4", U)
    marked = cell.stock(cytosol, label + "_ub_surface_erbb4", U)
    parts += (
        Erbb4HectTagging(docked=docked, donor=charged, spent=e2, thioester=thioester,
                         marked=marked, ligase=ligase, tagged=tagged,
                         ).named("l09_erbb4_" + label + "_tagging"),
    )
    start.update({thioester: 0 * U, marked: 0 * U})
