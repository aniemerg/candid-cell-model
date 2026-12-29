"""Q8NHY2, PMID 14739464. Human DET1, COP1, DDB1 and CUL4A
support c-Jun ubiquitination and degradation. Use the existing
l12_cdk10 nuclear ligase including its assembly and retirement.
Consider an optional accessible c-Jun pool outside AP-1 complexes.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l12_cdk10 import ligase
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus


class JunRecognition(PerRecognition):
    source = (
        "Borrow 1/(U T) client capture and donor transfer plus 0.5/T "
        "release. One occupied ligase becomes unavailable to ETS2 "
        "until escape or commitment. Assume complete chain formation "
        "per effective nuclear donor package as for ETS2."
    )


client = cell.stock(nucleus, "accessible_c_jun", U)
bound = cell.stock(nucleus, "crl4a_cop1_det1_c_jun", U)
tagged = cell.stock(nucleus, "tagged_c_jun", U)
occupied = cell.stock(nucleus, "proteasome_c_jun", U)
products = cell.stock(nucleus, "c_jun_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    JunRecognition(ligase=ligase, client=client, bound=bound, package=nuclear_donor, tagged=tagged),
    Access(pool=ligase).named("crl4a_cop1_access"),
    Access(pool=bound).named("cop1_jun_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=occupied).named("deliver_c_jun"),
    Process(bound=occupied, free=nuclear_slots, products=products).named("process_c_jun"),
)
start: dict[Stock, Quantity] = {
    client: 0 * U, bound: 0 * U, tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
