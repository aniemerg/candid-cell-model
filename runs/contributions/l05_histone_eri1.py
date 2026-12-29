"""PMID 14536070, 23202588 (mouse decay), PMC9745837 (human cells).
Select a late S-phase pulse by enabling export of decay-competent
ERI1. This partition is assumed, not a proposed timing mechanism.
Model ERI1 entry into the SLBP-bound stem, then TUT7 extension and
LSM1-7-assisted clearance. This resolves one intermediate, not a
required order for every tail. Assume four UMP per tail, retained
in inactive RNA. Compare SLIP1 capture, ALDH2 decapping and 5.8S
processing. Count ERI1 and SLBP in all three intermediates and LSM in
the last. Rapid SLBP return as in H2AProcessing. Borrow 1 T unit
encounters, with 0.25/T return on the H2A lifetime scale."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow, move
from runs.contributions.l04_h2a_slbp import slbp, template, inactive
from runs.contributions.l04_dcp2 import lsm
from runs.contributions.l05_eri1 import eri1
from runs.contributions.l10_tut7 import active, utp, ppi
from runs.contributions.l09_turnover import Access


class HistoneDecay(Component):
    source = __doc__
    free: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    slbp: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    lsm: Stock = reads_amount(U)
    tut7: Stock = reads_amount(U)
    utp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    export = parameter(0 / T, nonnegative=True)
    back = parameter(0.25 / T, nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    extend = parameter(1 / (U * U * T), nonnegative=True)
    digest = parameter(1 / T, nonnegative=True)
    outward = flow(source=nuclear, target=free, rate=export * nuclear)
    inward = flow(source=free, target=nuclear, rate=back * free)
    trim = cycle(rate=bind * free * template,
                 per_cycle=[move(1, template, trimmed), spend(1, free)])
    tag = cycle(rate=extend * tut7 * trimmed * utp,
                per_cycle=[move(1, trimmed, tagged), spend(4, utp), form(4, ppi)])
    engage = cycle(rate=bind * lsm * tagged,
                   per_cycle=[move(1, tagged, engaged), spend(1, lsm)])
    clear = cycle(rate=digest * engaged,
                  per_cycle=[move(1, engaged, inactive), form(1, free), form(1, slbp),
                             form(1, lsm)], publish_extent=True)


free = cell.stock(cytosol, "cytosolic_eri1", U)
trimmed = cell.stock(cytosol, "slbp_eri1_trimmed_h2a", U)
tagged = cell.stock(cytosol, "slbp_eri1_uridylated_h2a", U)
engaged = cell.stock(cytosol, "lsm_slbp_eri1_h2a", U)
reaction = HistoneDecay(
    free=free,
    trimmed=trimmed,
    tagged=tagged,
    engaged=engaged,
    nuclear=eri1,
    template=template,
    slbp=slbp,
    inactive=inactive,
    lsm=lsm,
    tut7=active,
    utp=utp,
    ppi=ppi,
)
parts: tuple[Component, ...] = (reaction, Access(pool=eri1).named("eri1_partition"),
    Access(pool=free).named("eri1_return"), Access(pool=lsm).named("lsm1_ring_access"),)
start: dict[Stock, Quantity] = {
    free: 0 * U,
    trimmed: 0 * U,
    tagged: 0 * U,
    engaged: 0 * U,
}
