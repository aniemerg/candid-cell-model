"""Q96JK2. doi:10.1038/s41467-022-34348-9 links SET7
methylation of SWI/SNF scaffolds to L3MBTL3–CRL4-DCAF5.
Select one effective monomethylated SMARCC1 site and assume
the accessible preassembly cohort is eligible. No turnover of
intact remodelers or LSD1 reversal over the pulse. Compare
SMARCC1:SMARCC2 assembly and DNMT1 removal at fixed SETD7.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_setd7 import active as setd7, sam, sah
from runs.contributions.l07_aebp2 import AebpTransfer
from runs.contributions.l07_smarcc import c1
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_phf20l1 import active, nuclear_donor, nuclear_slots, Delivery
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus


class ScaffoldMethylation(AebpTransfer):
    source = (
        "One SAM to SAH per marked SMARCC1. Match l02_setd7 "
        "unit-input transfer at 0.3/T in a dilute approximation. "
        "Do not transfer the TAF10 peptide Km."
    )


class ScaffoldRecognition(PerRecognition):
    source = (
        "One preassembled DCAF5 ligase per marked client. Borrow "
        "1 T unit binding and tagging with 2 T escape. Count one "
        "nuclear donor package and return ligase for DNMT1 access."
    )


marked, held, tagged, busy, retired = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "setd7_smarcc1_me1", "dcaf5_smarcc1_me1", "tagged_smarcc1_me1",
        "proteasome_smarcc1_me1", "retired_smarcc1_me1",
    )
)
parts: tuple[Component, ...] = (
    ScaffoldMethylation(enzyme=setd7, site=c1, product=marked, donor=sam, spent=sah),
    ScaffoldRecognition(ligase=active, client=marked, bound=held, package=nuclear_donor, tagged=tagged),
    Access(pool=active).named("dcaf5_ligase_access"),
    Access(pool=held).named("dcaf5_smarcc1_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_smarcc1"),
    Process(bound=busy, free=nuclear_slots, products=retired).named("process_smarcc1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
