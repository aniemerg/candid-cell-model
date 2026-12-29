"""Return an inducible Pol II cohort to the original EZH2 inventory.

Q06945 GO:0001228. Epithelial cell work (PMID 23764001) supports
direct positive control of Ezh2 expression. Assume this route is available
only in the supplied SOX4 cohort. Use the 0.001 U promoter weight and
binding times of l04_nkx28. Fold processing into template appearance.
Use shared ribosome kinetics, 1 T mean import and slower 10 T cytosolic
loss. Mature nuclear enzyme enters the pre-existing short-lived scenario
with reversible PRC2 assembly and no additional nuclear turnover assumed.
No extra partners or histone marks are supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, l04_nkx28 as sites, transcription as tx, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, free2, nucleus
from runs.protein_turnover import degradation


class SoxOccupancy(sites.PromoterBinding):
    source = "Q06945. One effective SOX4 occupancy unit per accessible site."


class EZH2Induction(mnt.MNTTemplate):
    source = "PMID 23764001. Allocate the SOX4-dependent share of other Pol II completions."


class EZH2Arrival(Component):
    source = "Assume import competes with precursor turnover and yields assembly-ready EZH2."
    precursor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)
    arrival = parameter(1 / T, nonnegative=True)
    enter = flow(source=precursor, target=available, rate=arrival * precursor, publish_total=True)


sox4 = cell.stock(nucleus, "available_sox4", U)
vacant = cell.stock(nucleus, "ezh2_vacant", U)
bound = cell.stock(nucleus, "ezh2_sox4", U)
message = cell.stock(cytosol, "ezh2_induced_mrna", U)
inactive = cell.stock(cytosol, "ezh2_inactive_mrna", U)
engaged = cell.stock(cytosol, "ezh2_ribosomes", U)
precursor = cell.stock(cytosol, "ezh2_precursor", U)
arrival = EZH2Arrival(precursor=precursor, available=free2)
parts: tuple[Component, ...] = (
    SoxOccupancy(free=sox4, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    EZH2Induction(
        productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
        available=bound, message=message,
    ),
    tr.MessageDecay(message=message, inactive=inactive).named("ezh2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("ezh2_translation"),
    degradation(precursor, 0.1 / T, source="Assumed pre-import EZH2 retirement."),
    arrival,
)
start: dict[Stock, Quantity] = {
    sox4: 0 * U, vacant: 0.001 * U, bound: 0 * U, message: 0 * U,
    inactive: 0 * U, engaged: 0 * U, precursor: 0 * U,
}
