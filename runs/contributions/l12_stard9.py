"""Q9P2P6, PMID 22153075. PMID 25501367 reports PLK1-dependent
marking and beta-TrCP turnover of STARD9 motor domains. Apply to
one accessible mitotic cohort of full-length protein as a hypothesis.
Compare unoccluded polymer and BTRC access at varied mobile PLK1.
Only occupied holds one lattice unit. Marked through products retain
one effective phosphate per STARD9. No spindle force inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l09_btrc as scf
from runs.contributions.l01_gravin import free as plk
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PoleContact(BAF45Binding):
    source = "Assume one lattice contact, 1/(U T) capture and 2 T residence as for Kid."


class MotorMark(Component):
    source = (
        "Assume other priming marks permissive. Transfer a single "
        "effective phosphate at 1/T with unit ATP and kinase. "
        "Only mobile protein can enter the committed turnover route."
    )
    free: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * free * kinase * atp,
                 per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)


class MotorRecognition(scf.PerRecognition):
    source = "Borrow PER1 encounter and package transfer 1/(U T), 0.5/T escape and one donor package."


free, occupied, marked, held, tagged, busy, products = states = tuple(
    cell.stock(cytosol, "stard9_" + name, U) for name in
    ("mobile", "on_lattice", "marked", "scf_bound", "tagged", "proteasome", "peptides")
)
parts: tuple[Component, ...] = (
    PoleContact(scaffold=polymer, partner=free, assembled=occupied),
    MotorMark(free=free, kinase=plk, marked=marked, atp=atp_c, adp=adp_c),
    MotorRecognition(ligase=scf.active, client=marked, bound=held, package=scf.donor, tagged=tagged),
    scf.Access(pool=free).named("stard9_free_access"),
    scf.Access(pool=held).named("stard9_scf_access"),
    scf.Delivery(extracted=tagged, available=scf.free, occupied=busy).named("deliver_stard9"),
    scf.Process(bound=busy, free=scf.free, products=products).named("process_stard9"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
