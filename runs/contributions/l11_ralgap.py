"""AKT2 marking permits 14-3-3 to restrict RalGAP access to RalA.

Compare GLUT4 delivery at fixed RalGPS1, receptor input and active AKT2.
Count one RGC1:RGC2 per GAP state, one phosphate per marked or occupied
complex and one gamma dimer per occupied complex. Each hydrolysis leaves
GDP on RalA. Active AKT2 is supplied separately in the stimulated pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_mitf_ywha import AdapterBinding, gamma
from runs.contributions.l08_ralgps1 import active, inactive
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_c2cd5 import akt2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RalReset(Component):
    source = (
        "R-HSA-1458463 PMID 21148297 adipocyte RGC1:RGC2, PMID 23386617 "
        "14-3-3 recruitment via Akt-dependent T715 in the experimental "
        "system. Resolve one functional mark. Assume complete local "
        "exclusion only while bound, unchanged catalytic activity. Borrow "
        "C2CD5 marking and dephosphorylation rates. Retain RalGPS1 "
        "matched 0.5/T GAP hazard at 1 U plus 0.25/T intrinsic reset. "
        "Assume 2/T protein access and buffered water. Hepatocyte "
        "subunit totals do not set assembled adipocyte levels."
    )
    kinase: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    rate_constant = parameter(0.5 / (U * T), nonnegative=True)
    ceiling = parameter(0.75 / T, nonnegative=True)
    access = share(loaded, capacity=ceiling * loaded, grant=proportional)
    limit = parameter(2 / T, nonnegative=True)
    available = share(gap, capacity=limit * gap, grant=proportional)
    choice = share(marked, capacity=limit * marked, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reverse = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * gap * atp,
                 per_cycle=[move(1, gap, marked), move(1, atp, adp)], publish_extent=True)
    erase = cycle(rate=reverse * marked, per_cycle=[move(1, marked, gap), form(1, pi)])
    hydrolyze = cycle(rate=rate_constant * (gap + marked) * loaded,
                      per_cycle=[move(1, loaded, spent), form(1, pi)], publish_extent=True)


class RgcCapture(AdapterBinding):
    source = "Assume gamma is accessible and use MITF unit association and 2 T mean residence."


gap = cell.stock(cytosol, "assembled_ralgapb_ralgapa2", U)
marked = cell.stock(cytosol, "ralgapb_phospho_ralgapa2", U)
bound = cell.stock(cytosol, "ralgapb_phospho_ralgapa2_ywhag", U)
reset = RalReset(kinase=akt2, gap=gap, marked=marked, loaded=active, spent=inactive,
                 pi=phosphate_c, atp=atp_c, adp=adp_c)
supply = synthesis(gap, 0 * U / T, source="Supply assembled GAP only with a selected RalA pulse.")
loss = degradation(gap, 0.1 / T, source="Borrow RalGPS1 mean lifetime of 10 T.")
parts: tuple[Component, ...] = (reset, supply, loss, RgcCapture(factor=marked, vacant=gamma, bound=bound))
start: dict[Stock, Quantity] = {gap: 0 * U, marked: 0 * U, bound: 0 * U}
