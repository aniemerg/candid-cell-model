"""R-HSA-5205681, PMID 21115803. Model PINK1 already entering a
polarized inner membrane. Use the sequential MPP and PARL interpretation
in PMC4028335, tracking a cytosolic N-degron fragment without adopting
the older Reactome residue range. The UBR-family route is one supported
disposal model, not a universal destination for cleaved protein.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_timm23_sort import mpp
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Process, free
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HealthyProcessing(Component):
    source = (
        "Use a single imported cohort. Assume water in excess and "
        "immediate retrotranslocation after intramembrane scission. "
        "Match both cuts to the COX4I1 unit-input timescale of 1 T. "
        "Retain separate N-terminal products in the membrane ledger."
    )
    incoming: Stock = reads_amount(U)
    mpp: Stock = reads_amount(U)
    leader: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    parl: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    first = parameter(1 / (U * T), nonnegative=True)
    second = parameter(1 / (U * T), nonnegative=True)
    trim = cycle(rate=first * mpp * incoming,
                 per_cycle=[spend(1, incoming), form(1, leader), form(1, intermediate)])
    cleave = cycle(rate=second * parl * intermediate,
                   per_cycle=[spend(1, intermediate), form(1, stub), form(1, released)],
                   publish_extent=True)


incoming, leader, intermediate, parl, stub = (
    cell.stock(matrix, name, U) for name in (
        "inner_membrane_pink1", "pink1_presequence", "mpp_processed_pink1",
        "active_parl", "pink1_membrane_remnant",
    )
)
released, ligase, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "parl_released_pink1", "ubr_n_degron_activity", "tagged_pink1_fragment",
        "proteasome_pink1_fragment", "pink1_fragment_peptide_equivalents",
    )
)
processing = HealthyProcessing(incoming=incoming, mpp=mpp, leader=leader,
                               intermediate=intermediate, parl=parl, stub=stub, released=released)
# Borrow the shared unit donor package and proteasome service law.
tagging = Tagging(ligase=ligase, donor=donor, client=released, tagged=tagged).named("tag_pink1_fragment")
parts: tuple[Component, ...] = (
    processing, tagging,
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_pink1_fragment"),
    Process(bound=busy, free=free, products=products).named("process_pink1_fragment"),
    *(rule for protein in (parl, ligase) for rule in (
        synthesis(protein, 0.05 * U / T, source="Balance unit competent enzyme supply."),
        degradation(protein, 0.05 / T, source="Borrow illustrative MPP mean life of 20 T."),
    )),
)
# At unit input compare PARL-active and inactive trajectories for
# proteasome occupancy. Stub equals released + tagged + busy + products.
start: dict[Stock, Quantity] = {
    incoming: 0 * U, leader: 0 * U, intermediate: 0 * U, parl: 1 * U, stub: 0 * U,
    released: 0 * U, ligase: 1 * U, tagged: 0 * U, busy: 0 * U, products: 0 * U,
}
