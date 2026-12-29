"""OPM-P01308-Q9UH77. PMID 26435498 separates an insulin response
in cultured cells from direct Akt and PKA transfer to Ser433 in vitro.
Start at active AKT1 as a conditional downstream proxy. Borrow WNK4
protection seen with the PKA stimulus for the same Akt-imposed mark.
Compare SPAK priming at fixed chloride and WNK4 pulse with KLHL3
supplied. Include tagged, busy and peptides alongside constitutive
retirement in the WNK4 balance. Tag fate after delivery unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_brf1_akt import AKTResponse, active as akt
from runs.contributions.l08_wnk4 import wnk, atp_c, adp_c
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Assembly, Tagging, core_c
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KLHL3Mark(AKTResponse):
    source = (
        "Assume rapid paired marking of two KLHL3 subunits on one "
        "assembled CRL3 set. One ATP per S433, two ATP total. Borrow "
        "BRF1 transfer scale of 1/T at unit AKT and ATP. Disable "
        "WNK4 recognition for the rest of this short pulse."
    )


adaptor = cell.stock(cytosol, "available_klhl3_sets", U)
active = cell.stock(cytosol, "active_crl3_klhl3", U)
blocked = cell.stock(cytosol, "crl3_klhl3_ps433_pair", U)
tagged = cell.stock(cytosol, "tagged_wnk4", U)
busy = cell.stock(cytosol, "proteasome_wnk4", U)
products = cell.stock(cytosol, "wnk4_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    synthesis(adaptor, 0 * U / T, source="Optional distal tubule cohort matched to WNK4."),
    Assembly(core=core_c, adaptor=adaptor, active=active).named("assemble_klhl3"),
    Access(pool=active).named("klhl3_assembled_access"),
    KLHL3Mark(kinase=akt, substrate=active, modified=blocked, atp=atp_c, adp=adp_c),
    *(degradation(pool, 0.1 / T, source="Borrow 10 T CRL3 lifetime for either form.")
      for pool in (active, blocked)),
    Access(pool=wnk).named("wnk4_klhl3_access"),
    Tagging(ligase=active, donor=donor, client=wnk, tagged=tagged).named("tag_wnk4"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_wnk4"),
    Process(bound=busy, free=free, products=products).named("process_wnk4"),
)
start: dict[Stock, Quantity] = {
    adaptor: 0 * U, active: 0 * U, blocked: 0 * U, tagged: 0 * U, busy: 0 * U, products: 0 * U,
}
