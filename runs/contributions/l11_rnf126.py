"""Finite mislocalized client pulse competes with VAMP2 for SGTA and BAG6.

Compare TRC40 insertion and free proteasomes with no competitor. Count
SGTA in sampled and BAG6 in held. Trace client from misplaced through
sampled, held, tagged, busy and products. Each tagged unit costs one
cytosolic donor package whose ultimate recovery lies outside this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l11_bag6 import sgta, scaffold
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MislocalizedCapture(Component):
    source = (
        "R-HSA-9617595, PMID 24981174 BAG6 recruitment of RNF126, "
        "Shao et al. Science 2017 SGTA client partition. Select failed "
        "targeting clients. Assume effective local recapture by BAG6 "
        "after SGTA release with buffered intermediate lifetime. Borrow "
        "VAMP2 0.5 T capture and circa 3 T release half-time at unit "
        "scaffold, budget two capture hazards, and borrow ULK1 tagging "
        "scale at unit donor. Release scaffold on tag completion."
    )
    misplaced: Stock = reads_amount(U)
    sgta: Stock = reads_amount(U)
    sampled: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    transfer = parameter(0.23 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    sgta_access = share(sgta, capacity=ceiling * sgta, grant=proportional)
    bag6_access = share(scaffold, capacity=ceiling * scaffold, grant=proportional)
    sample = cycle(rate=binding * misplaced * sgta,
                   per_cycle=[move(1, misplaced, sampled), spend(1, sgta)])
    commit = cycle(rate=transfer * sampled * scaffold,
                   per_cycle=[move(1, sampled, held), form(1, sgta), spend(1, scaffold)])
    tag = cycle(rate=activity * ligase * donor * held,
                per_cycle=[move(1, held, tagged), spend(1, donor), form(1, scaffold)],
                publish_extent=True)


ligase = cell.stock(cytosol, "active_rnf126", U)
misplaced, sampled, held, tagged, busy, products = (
    cell.stock(cytosol, "mislocalized_membrane_client_" + state, U)
    for state in ("free", "sgta", "bag6", "tagged", "proteasome", "peptide_equivalents")
)
route = MislocalizedCapture(misplaced=misplaced, sgta=sgta, sampled=sampled, scaffold=scaffold,
                           held=held, donor=donor, ligase=ligase, tagged=tagged)
parts: tuple[Component, ...] = (
    route,
    synthesis(ligase, 0.1 * U / T, source="Assume steady unit RNF126 supply."),
    degradation(ligase, 0.1 / T, source="Assume 10 T lifetime as for NEDD4L."),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_rnf126_client"),
    Process(bound=busy, free=free, products=products).named("process_rnf126_client"),
)
start: dict[Stock, Quantity] = {
    ligase: 1 * U, misplaced: 0 * U, sampled: 0 * U, held: 0 * U,
    tagged: 0 * U, busy: 0 * U, products: 0 * U,
}


# RNF126 (UniProt Q9BV68) supplies the cytosol pool read by MislocalizedCapture.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "RNF126", ligase, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
