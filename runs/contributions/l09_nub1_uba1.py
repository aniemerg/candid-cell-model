"""R-HSA-8956184. PMID 25768649 supports proteasomal disposal
of FAT10-conjugated UBE1. Assume the UBA1 subtype in cytosol
follows the NUB1 route of doi:10.1038/s41594-025-01527-3.
Supply a distinct preconjugated cohort, without consuming active
UBA1 a second time. Compare free FAT10 delivery at fixed shuttle.
Every state retains one FAT10 and one UBA1 equivalent through
peptide output. Docked and engaged hold one proteasome each.
No return of intact modifier or active UBA1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_nub1_fat10 import FatDelivery, mobile
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ConjugateDelivery(FatDelivery):
    source = (
        "Assume one accessible FAT10 domain per conjugate, same "
        "1/(U T) capture, 0.5/T escape, 0.5/(U T) docking and 1/T "
        "handoff as unconjugated FAT10. Release NUB1 before terminal "
        "processing at the shared proteasome turnover scale."
    )


client, held, docked, engaged, products = states = tuple(cell.stock(cytosol, name, U) for name in (
    "fat10_uba1", "nub1_fat10_uba1", "proteasome_nub1_fat10_uba1",
    "proteasome_engaged_fat10_uba1", "fat10_uba1_peptide_sets",
))
parts: tuple[Component, ...] = (
    ConjugateDelivery(adapter=mobile, client=client, held=held, slot=free, docked=docked, engaged=engaged),
    Access(pool=held).named("nub1_fat10_uba1_access"),
    Process(bound=engaged, free=free, products=products).named("process_fat10_uba1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
