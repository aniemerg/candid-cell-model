"""Replace the BK chain pulse with an equal TGN-retained cohort.

Compare potassium efflux with and without transferase. Count retained,
modified and available chains plus four per surface channel. Each acyl
transfer releases CoA. Each reversal returns free palmitate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l03_bk import chain
from runs.contributions.l05_pnpla2 import palmitate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChannelSorting(Component):
    source = (
        "Q8N966 RHEA:36683. PMID 22399288 HEK293 BK surface expression "
        "and trafficking support ZDHHC22/23 and APT1 control. Model one "
        "representative acyl acceptor per alpha chain and the limiting "
        "case of retention without acylation. Omit ZDHHC23 in this arm. "
        "Set each rate to 1/T at unit partners, matching BK recruitment. "
        "Use two pools/T access and buffered hydrolysis water."
    )
    transferase: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(modified, capacity=limit * modified, grant=proportional)
    addition = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    attach = cycle(rate=addition * transferase * retained * donor,
                   per_cycle=[move(1, retained, modified), move(1, donor, released)], publish_extent=True)
    hydrolyze = cycle(rate=removal * hydrolase * modified,
                      per_cycle=[move(1, modified, retained), form(1, acid)], publish_extent=True)
    export = flow(source=modified, target=ready, rate=transit * modified, publish_total=True)


active = cell.stock(cytosol, "golgi_active_zdhhc22", U)
apt1 = cell.stock(cytosol, "active_lypla1", U)
retained = cell.stock(cytosol, "tgn_retained_kcnma1", U)
modified = cell.stock(cytosol, "tgn_palmitoylated_kcnma1", U)
route = ChannelSorting(transferase=active, hydrolase=apt1, retained=retained, modified=modified,
                       ready=chain, donor=acyl_c, released=coa, acid=palmitate)
parts: tuple[Component, ...] = (route, *(
    process for protein in (active, apt1) for process in (
        synthesis(protein, 0.05 * U / T, source="Assume balanced production at unit stock."),
        degradation(protein, 0.05 / T, source="Borrow ZDHHC21 mean lifetime of 20 T."),
    )
))
start: dict[Stock, Quantity] = {active: 1 * U, apt1: 1 * U, retained: 0 * U, modified: 0 * U}
