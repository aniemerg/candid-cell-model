"""P60604. PMC8699718 human cell ERAD studies support AUP1
recruitment of UBE2G2 for HRD1 clients. Apply to an optional fraction
of presented glycoproteins. Take the HRD1 unit from the buffered
l09_erad route for the duration of explicit chain assembly.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_erad import active, presented, extracted
from runs.contributions.l09_per2 import E2Exchange
from runs.contributions.l09_uba1 import loaded, enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Aup1Recruitment(Component):
    source = (
        "Assume one AUP1 and one assembled HRD1 per retained client. "
        "Borrow 1 T unit encounter and 2 T residence before escape. "
        "After four transfers use the original 1 T extraction time "
        "at excess ATP and extraction machinery. Return both partners."
    )
    adaptor: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    finished: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    extraction = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * adaptor * ligase * substrate,
                 per_cycle=[spend(1, adaptor), spend(1, ligase), move(1, substrate, held)])
    detach = cycle(rate=escape * held,
                   per_cycle=[form(1, adaptor), form(1, ligase), move(1, held, substrate)])
    extract = cycle(rate=extraction * finished,
                    per_cycle=[form(1, adaptor), form(1, ligase), move(1, finished, released)])


class MembraneTransfer(Component):
    source = (
        "Assume rapid docking of charged UBE2G2 onto client-bound "
        "AUP1 and 1 T per transfer at unit E2. As in l09_ubr1 the "
        "four-Ub endpoint is a replaceable commitment proxy."
    )
    client: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(rate=activity * client * charged,
                     per_cycle=[move(1, client, product), move(1, charged, idle)])


aup1 = cell.stock(cytosol, "er_face_available_aup1", U)
idle = cell.stock(cytosol, "er_face_ube2g2", U)
charged = cell.stock(cytosol, "er_face_ube2g2_ub", U)
stages = tuple(cell.stock(cytosol, f"hrd1_aup1_client_ub_{i}", U) for i in range(5))
parts: tuple[Component, ...] = (
    E2Exchange(donor=loaded, acceptor=idle, released=enzyme, loaded=charged).named("charge_ube2g2"),
    Aup1Recruitment(adaptor=aup1, ligase=active, substrate=presented, held=stages[0],
                    finished=stages[-1], released=extracted),
    *(MembraneTransfer(client=stages[i], product=stages[i+1], charged=charged, idle=idle)
      .named(f"ube2g2_transfer_{i+1}") for i in range(4)),
    Access(pool=presented).named("presented_erad_access"),
    Access(pool=stages[0]).named("aup1_client_access"),
    Access(pool=idle).named("ube2g2_access"),
    Access(pool=charged).named("charged_ube2g2_access"),
    *(synthesis(s, 0 * U / T, source="Optional pulse of ER-localized partners.") for s in (aup1, idle)),
    *(degradation(s, 0.1 / T, source="Borrow free UBE2J2 lifetime.") for s in (aup1, idle)),
    Access(pool=aup1).named("aup1_access"),
)
start: dict[Stock, Quantity] = {
    aup1: 0 * U, idle: 0 * U, charged: 0 * U, **{s: 0 * U for s in stages},
}
