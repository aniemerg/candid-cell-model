"""R-HSA-5205681, PMID 21115803. Model PINK1 already entering a
polarized inner membrane. PMID 41161387 supports slow processing by
PMPCA:PMPCB and finds MPP cleavage dispensable for PARL action in
cells. Keep sequential processing as an alternative. Count a longer
membrane remnant on direct PARL cleavage. The UBR-family route is one supported
disposal model, not a universal destination for cleaved protein.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_timm23_sort import mpp
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HealthyProcessing(Component):
    source = (
        "Use a single imported cohort. Assume water in excess and "
        "immediate retrotranslocation after intramembrane scission. "
        "Assume either PARL cut at 1/T per unit protease. Borrow "
        "ATP5F1B MPP capture but slow PMPCB cleavage tenfold "
        "for a sensitivity comparison to in vitro trapping. "
        "Retain separate N-terminal products in the membrane ledger."
    )
    complexed: Stock = reads_amount(U)
    longer: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    mpp: Stock = reads_amount(U)
    leader: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    parl: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    first = parameter(1 / (U * T), nonnegative=True)
    second = parameter(1 / (U * T), nonnegative=True)
    slow = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=first * mpp * incoming,
                 per_cycle=[spend(1, incoming), spend(1, mpp), form(1, complexed)])
    trim = cycle(rate=slow * complexed,
                 per_cycle=[spend(1, complexed), form(1, mpp), form(1, leader), form(1, intermediate)],
                 publish_extent=True)
    direct = cycle(rate=second * parl * incoming,
                   per_cycle=[spend(1, incoming), form(1, longer), form(1, released)],
                   publish_extent=True)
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
occupied = cell.stock(matrix, "mpp_pre_pink1", U)
long_stub = cell.stock(matrix, "pink1_membrane_remnant_with_leader", U)
processing = HealthyProcessing(complexed=occupied, longer=long_stub,
                               incoming=incoming, mpp=mpp, leader=leader,
                               intermediate=intermediate, parl=parl, stub=stub, released=released)
# Borrow the shared unit donor package and proteasome service law.
tagging = Tagging(ligase=ligase, donor=donor, client=released, tagged=tagged).named("tag_pink1_fragment")
parts: tuple[Component, ...] = (
    processing, tagging, Access(pool=incoming).named("pink1_processing_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_pink1_fragment"),
    Process(bound=busy, free=free, products=products).named("process_pink1_fragment"),
    *(rule for protein in (parl, ligase) for rule in (
        synthesis(protein, 0.05 * U / T, source="Balance unit competent enzyme supply."),
        degradation(protein, 0.05 / T, source="Borrow illustrative MPP mean life of 20 T."),
    )),
)
# At unit input compare PARL-active and inactive trajectories for
# proteasome occupancy. Both stubs together equal released + tagged + busy + products.
start: dict[Stock, Quantity] = {
    # At matched ATP5F1B input compare free MPP and beta delivery.
    occupied: 0 * U, long_stub: 0 * U, incoming: 0 * U, leader: 0 * U, intermediate: 0 * U, parl: 1 * U, stub: 0 * U,
    released: 0 * U, ligase: 1 * U, tagged: 0 * U, busy: 0 * U, products: 0 * U,
}
