"""P61353, human pre-60S PMID 32669547. Follow one eL27 per
selected particle, distinct from uL15 (RPL27A). Represent a
conditional branch of ITS2-processed RPL35A particles for which
5S RNP, eL31, uL15 and eL27 are all explicit. For full dependence
set l05_rpl35a.reaction.maturation to zero. Use a stable transcript
pulse. Borrow RPL31 protein import and capture times and TEX10
maturation at unit partners. The ordering groups requirements
for accounting. One 5S RNP becomes unavailable for MDM2 binding
on docking. Retain one 28S/5.8S set through both intermediates."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.protein_turnover import degradation
from runs.nuclear_inventory import cell
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions import translation as tr
from runs.contributions.l05_rpl35a import bound
from runs.contributions.l05_rpl5 import rnp
from runs.contributions import l05_tex10 as rix


class El27Assembly(Component):
    source = __doc__
    protein: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    inserted: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    rnp: Stock = reads_amount(U)
    el31: Stock = reads_amount(U)
    ul15: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(protein, capacity=ceiling * protein, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=protein, target=imported, rate=transit * protein)
    allocation = share(bound, capacity=ceiling * bound, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    incorporate = cycle(rate=capture * bound * imported,
                        per_cycle=[spend(1, bound), spend(1, imported), form(1, inserted)])
    dock = cycle(rate=capture * inserted * rnp,
                 per_cycle=[spend(1, inserted), spend(1, rnp), form(1, docked)])
    finish = cycle(rate=rix.reaction.maturation * docked * el31 * ul15,
                   per_cycle=[spend(1, docked), spend(1, el31), spend(1, ul15), form(1, particle)],
                   publish_extent=True)


protein = cell.stock(cytosol, "free_rpl27", U)
imported = cell.stock(nucleus, "free_rpl27", U)
message = cell.stock(cytosol, "rpl27_mrna", U)
engaged = cell.stock(cytosol, "rpl27_ribosomes", U)
inserted = cell.stock(nucleus, "rpl35a_el27_pre60s", U)
docked = cell.stock(nucleus, "rpl35a_el27_5s_pre60s", U)
reaction = El27Assembly(
    protein=protein,
    imported=imported,
    message=message,
    engaged=engaged,
    inserted=inserted,
    docked=docked,
    bound=bound,
    rnp=rnp,
    el31=rix.l05_rpl31.imported,
    ul15=rix.l06_rpl27a.nuclear,
    particle=rix.l06_gtpbp4.particle,
)
parts: tuple[Component, ...] = (reaction, 
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rpl27"),
    degradation(protein, 0.1 / T, source="Borrow RPL31 loss for free cytosolic protein."),
)
start: dict[Stock, Quantity] = {
    protein: 0 * U,
    imported: 0 * U,
    message: 0 * U,
    engaged: 0 * U,
    inserted: 0 * U,
    docked: 0 * U,
}
