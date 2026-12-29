"""Q9H672. PMID 40440427 supports HP1-mediated ASB7 recruitment
and SUV39H1 turnover. Select the interphase cohort with permissive
ASB7 phosphorylation state. Assume new contacts of free SUV39H1
with tethered ligase. Exclude STK38- and RRP8-bound writers. Compare
their availability and K9 trimethylation as ASB7 varies. This branch
does not remove preexisting histone marks.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_setdb2 import bound_a
from runs.contributions.l07_stk38 import suv39h1
from runs.contributions.l09_beclin import BeclinRetention
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import Tagging, nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class HeterochromatinDock(BeclinRetention):
    source = (
        "One preassembled CUL5-RBX2-ELOB/C-ASB7 per HP1alpha "
        "reader unit. Assume unit-input 1 T capture, 2 T residence "
        "and retention of the marked tail throughout docking."
    )


active, docked, tagged, busy, retired = (
    cell.stock(nucleus, name, U) for name in (
        "active_crl5_asb7", "k9me3_hp1alpha_crl5_asb7", "tagged_suv39h1",
        "proteasome_suv39h1", "suv39h1_peptide_units",
    )
)
# Add docked to HP1, K9me3 and ASB7 totals. Count the tagged,
# occupied and peptide states alongside basal SUV39H1 retirement.
parts: tuple[Component, ...] = (
    HeterochromatinDock(anchor=bound_a, complex_pool=active, tethered=docked),
    Access(pool=bound_a).named("k9me3_hp1alpha_access"),
    Access(pool=active).named("crl5_asb7_access"),
    # HP1 release here and CDK1 block in l09_asb7_cdk1 both draw on it.
    Access(pool=docked).named("l09_docked_asb7_access"),
    Tagging(ligase=docked, donor=nuclear_donor, client=suv39h1,
            tagged=tagged).named("tag_suv39h1"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_suv39h1"),
    Process(bound=busy, free=nuclear_slots, products=retired).named("process_suv39h1"),
    synthesis(active, 0 * U / T, source="Optional nuclear CRL5-ASB7 pulse."),
    degradation(active, 0.1 / T, source="Borrow free E3 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, docked, tagged, busy, retired)}
