"""Q96SW2. doi:10.1038/s41586-022-05333-5 demonstrates cereblon
recognition of C-terminal cyclic imides and hydrolysis products.
Select an optional cohort of nuclear protein fragments arriving
with the exposed modification. No specific parent protein or CUL4B
assignment. Compare MEIS2 clearance at matched CRBN supply. Count
held once in fragment, DDB1, CRBN and CUL4A totals. Hydrolyzed
material remains intact but exits this recognition route.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_crbn import a
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus


class ImideRecognition(PerRecognition):
    source = (
        "Use one accessible fragment per CRL4A-CRBN, 1/(U T) "
        "encounter and transfer, release 0.5/T as for PER1. "
        "Return active ligase after one charged package."
    )


class ImideOpening(Component):
    source = (
        "Pool hydrolyzed isomers. Buffered water, assumed protection "
        "in the binding pocket. Choose free hazard 0.1/T as a slow "
        "limit relative to recognition at one U ligase."
    )
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    decay = parameter(0.1 / T, nonnegative=True)
    hydrolyze = flow(source=closed, target=opened, rate=decay * closed)


client, opened, held, tagged, busy, retired = states = tuple(cell.stock(nucleus, name, U) for name in (
    "cyclic_imide_fragments", "hydrolyzed_imide_fragments", "crl4a_crbn_imide",
    "tagged_imide_fragments", "proteasome_imide_fragments", "retired_imide_fragments",
))
parts: tuple[Component, ...] = (
    ImideRecognition(ligase=a, client=client, bound=held, package=nuclear_donor, tagged=tagged),
    ImideOpening(closed=client, opened=opened),
    Access(pool=a).named("crl4a_crbn_access"),
    Access(pool=client).named("imide_fragment_access"),
    Access(pool=held).named("crl4a_crbn_imide_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_imide"),
    Process(bound=busy, free=nuclear_slots, products=retired).named("process_imide"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
