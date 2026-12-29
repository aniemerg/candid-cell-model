"""Q9UJX3. PMID 34942119 supports APC7-dependent recruitment
and Ki-67 turnover by Cdh1-APC in developing mouse neurons. Apply
to accessible human Ki-67 during a conditional postmitotic pulse.
Assume newly enclosed nuclei can capture mobile APC-FZR1.
Compare late cyclin B elongation at equal FZR1 with varying Ki-67.
Count occupied ligase in APC7, FZR1 and Ki-67 totals.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fzr1 import active
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus


class KiRecognition(PerRecognition):
    source = (
        "APC7 facilitates recognition within the complete ligase. "
        "Lump rapid nuclear access with binding, returning the intact "
        "complex to mobile APC-FZR1 after transfer or escape. Borrow "
        "1 T unit capture, 2 T residence and a single effective "
        "nuclear chain package. APC11 and the E2 catalyze transfer."
    )


client, held, tagged, busy, products = (
    cell.stock(nucleus, name, U) for name in (
        "accessible_mki67", "apc7_fzr1_mki67", "tagged_mki67",
        "proteasome_mki67", "mki67_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    KiRecognition(ligase=active, client=client, bound=held, package=nuclear_donor, tagged=tagged),
    Access(pool=held).named("apc7_mki67_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_mki67"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_mki67"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (client, held, tagged, busy, products)}
