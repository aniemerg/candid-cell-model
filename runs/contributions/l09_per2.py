"""R-HSA-9932510. PMID 15767683 supports CKIepsilon-dependent
beta-TrCP recruitment for murine PER2. Track a degradation-primed
cytosolic human PER2 pulse distinct from l07_clock bulk material.

Q712K3. PMID 38326650 supports K48 extension by CRL-bound UBE2R2.
The annotated 111 micromolar Km is for acceptor ubiquitin, not E1
loading or the local tethered acceptor here. PMC6975927 SCF-betaTrCP
peptide assays motivate the UBE2D-to-UBE2R division of labor. Borrow
this route for PER2 as a hypothesis without assigning exclusive E2s.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_btrc import active
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_uba1 import enzyme, loaded, charged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class E2Exchange(Component):
    source = "Borrow UBE2D charging time of 0.5 T at unit loaded UBA1."
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    transfer = parameter(2 / (U * T), nonnegative=True)
    charge = cycle(rate=transfer * donor * acceptor,
                   per_cycle=[move(1, donor, released), move(1, acceptor, loaded)])


class Per2Recognition(Component):
    source = (
        "Borrow PER1 encounter and escape scales. One UBE2D-bound Ub "
        "primes each client at the original unit donor rate. Assume "
        "retention on the ligase after successful priming."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=encounter * ligase * client,
                 per_cycle=[spend(1, ligase), spend(1, client), form(1, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, ligase), form(1, client)])
    prime = cycle(rate=transfer * donor * bound,
                  per_cycle=[move(1, donor, discharged), move(1, bound, primed)])


class ChainGrowth(Component):
    source = (
        "Assume three rapid extensions to a four-Ub commitment proxy. "
        "Set each step to twice the priming coefficient without mapping "
        "milliseconds to T. No removal of attached Ub during this pulse."
    )
    previous: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    transfer = parameter(2 / (U * T), nonnegative=True)
    grow = cycle(rate=transfer * donor * previous,
                 per_cycle=[move(1, donor, discharged), move(1, previous, extended)])


class ChainRelease(Component):
    source = "Assume 1 T mean residence after chain completion."
    ligase: Stock = reads_amount(U)
    finished: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    rate_out = parameter(1 / T, nonnegative=True)
    release = cycle(rate=rate_out * finished,
                    per_cycle=[spend(1, finished), form(1, ligase), form(1, tagged)])


idle = cell.stock(cytosol, "free_ube2r2", U)
ready = cell.stock(cytosol, "ube2r2_ub_thioester", U)
client = cell.stock(cytosol, "degron_phosphorylated_per2", U)
bound = cell.stock(cytosol, "scf_btrc_phospho_per2", U)
chain = tuple(cell.stock(cytosol, f"scf_btrc_per2_ub_{i}", U) for i in range(1, 5))
tagged = cell.stock(cytosol, "tagged_phospho_per2", U)
occupied = cell.stock(cytosol, "proteasome_per2", U)
products = cell.stock(cytosol, "per2_peptide_equivalents", U)
# UBE2R2 (UniProt Q712K3, GO:0004842) supplies the cytosol pool read by E2Exchange.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_ube2r2 = measured_lifetime("UBE2R2", idle)
expression_birth = expression_sources.supply(
    "UBE2R2", life_ube2r2.arrival, life_ube2r2.input(0.025 * U / T, 0.1 / T),
    source='Assume supply equal to cytosolic UBE2D.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    E2Exchange(donor=loaded, acceptor=idle, released=enzyme, loaded=ready),
    Access(pool=loaded).named("uba1_thioester_access"),
    Access(pool=idle).named("ube2r2_access"),
    Access(pool=ready).named("charged_ube2r2_access"),
    *expression_birth.parts,
    life_ube2r2.retire(0.1 / T, source="Borrow 10 T free E2 lifetime."),
    Per2Recognition(ligase=active, client=client, bound=bound, donor=charged,
                    discharged=e2, primed=chain[0]),
    Access(pool=bound).named("bound_per2_access"),
    *(ChainGrowth(previous=chain[i], donor=ready, discharged=idle,
                  extended=chain[i + 1]).named(f"extend_per2_{i + 1}") for i in range(3)),
    ChainRelease(ligase=active, finished=chain[-1], tagged=tagged),
    Delivery(extracted=tagged, available=free, occupied=occupied).named("deliver_per2"),
    Process(bound=occupied, free=free, products=products).named("process_per2"),
)
# Each chain intermediate carries one SCF and one client. Supply free Ub
# alongside client to permit completion. No generic packages are spent.
start: dict[Stock, Quantity] = {
    idle: 0.25 * U, ready: 0 * U, client: 0 * U, bound: 0 * U,
    tagged: 0 * U, occupied: 0 * U, products: 0 * U, **{s: 0 * U for s in chain},
}
start.update(expression_birth.start)
parts = (*parts, *life_ube2r2.acquisition)
start.update(life_ube2r2.start)
