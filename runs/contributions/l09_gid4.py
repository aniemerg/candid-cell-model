"""Q8IVV7. PMID 38773330 links GID4 to HMGCS1 abundance.
doi:10.1038/s42003-024-07371-3 finds muskelin dependence in HeLa.
Use the optional unmodified muskelin-CTLH cohort as permissive for
recruitment. Assume one accessible synthase equivalent per complex,
inactive during capture. Keep l10_hmgcs1 basal synthesis and loss.
Follow mevalonate supply and competition with muskelin self-tagging.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_gid import charged, idle
from runs.contributions.l09_mkln1 import HeldTransfer, MuskelinRelease, stages
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l10_hmgcs1 import hmgcs1
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Gid4Recognition(InhibitorBinding):
    source = (
        "Borrow muskelin encounter 1/(U T), dissociation 0.5/T. "
        "Assume distributable charged UBE2H and four successive "
        "transfers at 1/(U T) as for muskelin. The chain threshold "
        "and retention through all transfers are illustrative."
    )


held = tuple(cell.stock(cytosol, f"gid4_mkln1_hmgcs1_ub_{i}", U) for i in range(4))
tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "hmgcs1_ub4", "proteasome_hmgcs1", "hmgcs1_peptide_equivalents",
    )
)
# Each held state reserves one GID4 complex and one muskelin. Release
# both together after transfer four, leaving all tags with the client.
parts: tuple[Component, ...] = (
    Gid4Recognition(inhibitor=stages[0], partner=hmgcs1, bound=held[0]),
    Access(pool=hmgcs1).named("hmgcs1_access"),
    Access(pool=held[0]).named("gid4_hmgcs1_access"),
    *(HeldTransfer(current=held[i], following=held[i+1], loaded=charged,
                   idle=idle).named(f"hmgcs1_transfer_{i+1}") for i in range(3)),
    MuskelinRelease(current=held[-1], tagged=tagged, enzyme=stages[0],
                    loaded=charged, idle=idle).named("hmgcs1_transfer_4"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_hmgcs1"),
    Process(bound=busy, free=free, products=products).named("process_hmgcs1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*held, tagged, busy, products)}
