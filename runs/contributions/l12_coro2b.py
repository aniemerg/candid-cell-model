"""Q9UQ03. PMID 29162887 reports late recruitment to ventral
adhesions in human podocytes and association with vinculin and
talin. Use the existing tension-permissive talin-vinculin unit as
one optional mature contact. Its precise matrix ligand is a model
choice. Association need not imply direct binding to both proteins.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_tln1 import held, adhesion
from runs.contributions.l01_vcl import free
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LateContact(TransContact):
    source = "One CORO2B per reinforced contact, assumed 1/(U T) capture and 0.5/T escape."


class ReinforcementLoss(Component):
    source = (
        "Test accelerated vinculin departure as one explanation "
        "for reduced adhesion. Assume 1/T release while occupied "
        "versus 0.25/T basal, leaving talin and its ligand intact."
    )
    occupied: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    coronin: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    leave = cycle(rate=release * occupied,
                  per_cycle=[move(1, occupied, scaffold), form(1, linker), form(1, coronin)],
                  publish_extent=True)


mobile = cell.stock(cytosol, "ventral_coro2b", U)
contact = cell.stock(cytosol, "coro2b_tnc_itgav_itgb3_tln1_vcl", U)
parts: tuple[Component, ...] = (
    LateContact(receptor=mobile, sites=held, occupied=contact),
    Access(pool=held).named("coro2b_talin_access"),
    Access(pool=contact).named("coro2b_contact_access"),
    ReinforcementLoss(occupied=contact, scaffold=adhesion, linker=free, coronin=mobile),
)
# Compare paxillin recruitment at fixed vinculin across CORO2B inputs.
# Count contact toward all l01_tln1 constituents and CORO2B.
start: dict[Stock, Quantity] = {mobile: 0 * U, contact: 0 * U}
