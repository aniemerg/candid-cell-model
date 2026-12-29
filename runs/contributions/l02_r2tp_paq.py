"""CPX-6143 and PMID 31738558. Reuse l12_ruvbl ring separation
rather than trapping the input double ring. Human single-ring
structure doi:10.1038/s41467-018-03942-1. One RPAP3:PIH1D1
pair per retained ring is a model choice. Add a complementary
PFDL partner set before the existing ASDURF and PFDN2/6 steps.
Use this pulse in place of preloaded PAQ complements. Assembly
order is bookkeeping. No independent store of spare RUVBL rings.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_asdurf import Complementation, partners
from runs.contributions.l12_ruvbl import complexed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RingCommitment(Complementation):
    source = (
        "Assume stable association at 1/(U T) with a set containing "
        "PDRG1, URI1, UXT and residual non-R2TP partners. Retain the "
        "ADP equivalent tracked by l12_r2tp_cycle. HSP90 remains "
        "exchangeable before capture and implicit for PAQ clients."
    )


remaining = cell.stock(cytosol, "paq_partners_without_r2tp_asdurf_pfdn26", U)
parts: tuple[Component, ...] = (
    RingCommitment(subunit=complexed, partners=remaining, complete=partners),
)
# Compare DNAAF1 ring recruitment and Pol II/U5 maturation while
# varying PIH1D1 at matched RPAP3. Count three each RUVBL1/2 and
# one adaptor pair per downstream complement or PAQosome state.
start: dict[Stock, Quantity] = {remaining: 0 * U}
