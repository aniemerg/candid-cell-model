"""O75382. PMID 26527743, mouse hippocampal synaptic gamma-actin
turnover. Conditional neuronal cohort only. Assume accessibility
after filament dissociation, retaining ADP until proteolysis. Do not
apply this selectivity to the separate ACTB turnover proxy.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, free
from runs.contributions.l10_exchange import adp_c
from runs.contributions.l12_actg1 import resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ActinClearance(Component):
    source = (
        "Borrow l09_turnover 0.75/T effective clearance after commitment "
        "by one donor package. Release one ADP per degraded molecule. "
        "Retain the acetyl group in peptide equivalents."
    )
    busy: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    products: Stock = reads_amount(U)
    turnover = parameter(0.75 / T, nonnegative=True)
    degrade = cycle(rate=turnover * busy,
                    per_cycle=[spend(1, busy), form(1, available), form(1, adp), form(1, products)])


active = cell.stock(cytosol, "synaptic_active_trim3", U)
tagged = cell.stock(cytosol, "trim3_tagged_actg1_adp", U)
occupied = cell.stock(cytosol, "proteasome_actg1_adp", U)
products = cell.stock(cytosol, "actg1_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    Tagging(ligase=active, donor=donor, client=resting, tagged=tagged).named("trim3_actg1"),
    Access(pool=resting).named("soluble_actg1_adp_access"),
    Delivery(extracted=tagged, available=free, occupied=occupied).named("deliver_actg1"),
    ActinClearance(busy=occupied, available=free, adp=adp_c, products=products),
    synthesis(active, 0 * U / T, source="Optional local TRIM3 pulse."),
    degradation(active, 0.1 / T, source="Borrow 10 T active lifetime from MKRN1."),
)
start: dict[Stock, Quantity] = {active: 0 * U, tagged: 0 * U, occupied: 0 * U, products: 0 * U}
