"""CPX-1282 lists CPX-1771(0) and P14543(0). Assume one nidogen-1
per alpha2-beta1-gamma1 trimer without interpreting unresolved counts.
Borrow beta-gamma retention until trimer assembly from laminin-111
expression experiments (PMID 9294185). Apply the ordering provisionally
to laminin-211. Only intact trimers enter this secretory cohort.
Free alpha secretion and crosslinking remain outside the pulse.

Supply the three chains independently. At unit inputs assume 1 T for
each assembly and secretion step. Match l12_laminin111 retention and
release so the two matrix cohorts compete on equal terms for nidogen.
Count one beta and one gamma in each intermediate, alpha from trimer
onward and one linker per retained trimer."""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share,
    spend,
)
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow
from runs.contributions.l12_laminin111 import nidogen


class Laminin211(Component):
    source = __doc__
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    nidogen: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / (U * T), nonnegative=True)
    secretion = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    pair = cycle(rate=pairing * beta * gamma,
                 per_cycle=[spend(1, beta), spend(1, gamma), form(1, paired)])
    assemble = cycle(rate=completion * alpha * paired,
                     per_cycle=[spend(1, alpha), spend(1, paired), form(1, trimer)])
    export = flow(source=trimer, target=outside, rate=secretion * trimer, publish_total=True)
    retain = cycle(rate=capture * outside * nidogen,
                   per_cycle=[spend(1, outside), spend(1, nidogen), form(1, retained)])
    separate = cycle(rate=release * retained,
                     per_cycle=[spend(1, retained), form(1, outside), form(1, nidogen)])


alpha = cell.stock(cytosol, "er_lama2", U)
beta = cell.stock(cytosol, "er_lamb1", U)
gamma = cell.stock(cytosol, "er_lamc1", U)
paired = cell.stock(cytosol, "er_lamb1_lamc1", U)
trimer = cell.stock(cytosol, "er_laminin211", U)
outside = cell.stock(cytosol, "extracellular_laminin211", U)
retained = cell.stock(cytosol, "matrix_cpx1282", U)
reaction = Laminin211(
    alpha=alpha,
    beta=beta,
    gamma=gamma,
    paired=paired,
    trimer=trimer,
    outside=outside,
    retained=retained,
    nidogen=nidogen,
)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (reaction,
    SharedDraw(pool=beta).named("cytosol_er_lamb1_shared_draw"), )
start: dict[Stock, Quantity] = {
    alpha: 0 * U,
    beta: 0 * U,
    gamma: 0 * U,
    paired: 0 * U,
    trimer: 0 * U,
    outside: 0 * U,
    retained: 0 * U,
}
