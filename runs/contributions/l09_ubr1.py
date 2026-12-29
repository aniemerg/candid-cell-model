"""O95260 RHEA:10208. l12_ntaq1 owns ATE1 and the Arg-tRNA debit.
PMID 20835242 human UBR-box structures and binding measurements
support N-terminal arginine recognition. In an optional accessible
client cohort assume the remaining context also permits ubiquitination.
No transfer of peptide affinity to intact client kinetics.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_ntaq1 import modified
from runs.contributions.l09_uba6 import use1, charged
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArgRecognition(Component):
    source = (
        "Q9H832, Mol Cell S1097276511004618. UBA6-USE1 supports UBR "
        "turnover of arginylated substrates. Borrow this pairing for "
        "the exposed ATE1 product. Assume 1 T capture at unit input "
        "and 2 T residence before unproductive escape."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    finished: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * ligase * client,
                 per_cycle=[spend(1, ligase), spend(1, client), form(1, bound)])
    escape = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, ligase), form(1, client)])
    commit = cycle(rate=delivery * finished,
                   per_cycle=[spend(1, finished), form(1, ligase), form(1, tagged)])


class Use1Transfer(Component):
    source = (
        "Assume USE1 supplies successive Ub additions on retained "
        "substrate, 1 T each at unit charged E2 and a four-Ub commitment "
        "proxy followed by 1 T release. No linkage assigned."
    )
    client: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(rate=activity * donor * client,
                     per_cycle=[move(1, donor, empty), move(1, client, product)])


active = cell.stock(cytosol, "active_ubr1", U)
bound = cell.stock(cytosol, "ubr1_arginylated_glu_client", U)
tagged = cell.stock(cytosol, "tagged_arginylated_glu_client", U)
occupied = cell.stock(cytosol, "proteasome_arginylated_glu_client", U)
products = cell.stock(cytosol, "arginylated_glu_client_peptides", U)
chain = (bound, *(cell.stock(cytosol, f"ubr1_arg_client_ub_{i}", U) for i in range(1, 5)))
parts: tuple[Component, ...] = (
    ArgRecognition(ligase=active, client=modified, bound=bound, finished=chain[-1], tagged=tagged),
    *(Use1Transfer(client=chain[i], product=chain[i+1], donor=charged, empty=use1)
      .named(f"ubr1_transfer_{i+1}") for i in range(4)),
    Access(pool=charged).named("charged_ube2z_access"),
    Access(pool=active).named("ubr1_access"),
    Access(pool=bound).named("ubr1_bound_access"),
    Delivery(extracted=tagged, available=free, occupied=occupied).named("deliver_ubr1_client"),
    Process(bound=occupied, free=free, products=products).named("process_ubr1_client"),
    synthesis(active, 0 * U / T, source="Optional UBR1 pulse enables the downstream route."),
    degradation(active, 0.05 / T, source="Borrow ATE1 20 T effective lifetime for idle UBR1."),
)
# Include all chain and downstream states in the client and transferred Arg totals.
start: dict[Stock, Quantity] = {
    active: 0 * U, **{s: 0 * U for s in chain}, tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
