"""R-HSA-9937412 black-box event PMIDs 28892042 and 33243891.
Follow a stalled 55S with mRNA, peptidyl-tRNA and second tRNA.
Keep separate from ICT1 open-A-site substrates. The splitter and
its energetic cost are unknown. Model an effective separation
followed by binding of the anti-association module. Do not assign
catalytic splitting to MALSU1, MIEF1 microprotein or NDUFAB1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mrps10 import small
from runs.contributions.l03_mtrfr import scaffold, split
from runs.contributions.l10_acp import free
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class StalledSubunits(Component):
    source = (
        "Assume 1 T mean separation as a sensitivity choice. "
        "Retain all RNA on 39S. Borrow MTRFR unit binding time "
        "for capture with one MALSU1:MIEF1-MP and one NDUFAB1. "
        "Assume no reassociation during this interval."
    )
    stalled: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    ssu: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    acp: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    k = parameter(1 / (U * U * T), nonnegative=True)
    separate = cycle(rate=release * stalled,
                     per_cycle=[move(1, stalled, retained), form(1, ssu)], publish_extent=True)
    capture = cycle(rate=k * retained * anchor * acp,
                    per_cycle=[move(1, retained, protected), spend(1, anchor), spend(1, acp)],
                    publish_extent=True)


stalled = cell.stock(matrix, "stalled_55s_two_trna", U)
retained = cell.stock(matrix, "stalled_39s_two_trna", U)
parts: tuple[Component, ...] = (
    StalledSubunits(stalled=stalled, retained=retained, protected=split, ssu=small,
                    anchor=scaffold, acp=free),
)
# Vary shared NDUFAB1 at fixed stalled and scaffold pulse. Each
# separation returns one 28S before 39S recovery through MTRFR.
# Niu PMID 35579278 EV2 Tab3 row 8068 median 14600 MALSU1 copies
# per primary hepatocyte n=3 cannot resolve free scaffold or scale U.
start: dict[Stock, Quantity] = {stalled: 0 * U, retained: 0 * U}
