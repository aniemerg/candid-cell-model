"""Q5T447. PMID 18194665 supports Tara binding and degradation
in cultured cells. PMID 41690955 supports UBE2D preference. Borrow
that donor for cytosolic Tara (TRIOBP-1), using an optional pulse.
Assume four sequential transfers sufficient for commitment without
specifying linkage. Keep attached Ub equivalents on the retired
client ledger, without inferring release of free Ub at delivery.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_per2 import E2Exchange
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_uba1 import charged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HectLoading(E2Exchange):
    source = "Borrow 2/(U T) thioester exchange from UBA1 relay for E2 to HECT."


class TaraTransfer(Component):
    source = (
        "Assume distributive transfer on WWP1 1 T scale at 1 U "
        "acceptor for both initiation and extension."
    )
    loaded: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    attach = cycle(rate=transfer * loaded * client,
                   per_cycle=[move(1, loaded, idle), move(1, client, modified)])


idle = cell.stock(cytosol, "active_hectd3", U)
loaded = cell.stock(cytosol, "hectd3_ub_thioester", U)
stages = tuple(cell.stock(cytosol, f"tara_ub_{i}", U) for i in range(5))
busy = cell.stock(cytosol, "proteasome_tara", U)
products = cell.stock(cytosol, "tara_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    HectLoading(donor=charged, acceptor=idle, released=e2, loaded=loaded),
    Access(pool=idle).named("hectd3_access"),
    Access(pool=loaded).named("hectd3_ub_access"),
    *(TaraTransfer(loaded=loaded, idle=idle, client=stages[i],
                   modified=stages[i+1]).named(f"tara_transfer_{i}") for i in range(4)),
    Delivery(extracted=stages[-1], available=free, occupied=busy).named("deliver_tara"),
    Process(bound=busy, free=free, products=products).named("process_tara"),
    synthesis(idle, 0 * U / T, source="Conditional ligase pulse alongside Tara."),
    degradation(idle, 0.1 / T, source="Assume 10 T idle lifetime with loaded enzyme protected."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (idle, loaded, *stages, busy, products)}


# HECTD3 (UniProt Q5T447, GO:0004842) supplies the cytosol pool read by HectLoading.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "HECTD3", idle, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
