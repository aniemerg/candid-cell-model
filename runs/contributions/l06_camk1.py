"""Compare CYFIP1 occupancy and MAP1B starts at equal scaffold totals.
Count both free and cap-bound forms in each phosphorylation state. Only
the active Ca/calmodulin kinase pulse is resolved. No mark loss during it.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l06_eif4g3 as scaffold, l05_cap as cap, translation as tr
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CaMKIRecruitment(Component):
    source = (
        "PMID 14507913 direct CaMKI phosphorylation of HEK293T eIF4GII. "
        "PMC3346851 HEK293 and neuronal eIF4F recruitment. Assume twofold "
        "higher cap association (4/(U T)) retaining 0.5/T release. "
        "Assume 1/(U^2 T) kinase activity and 3/T free scaffold access. "
        "Borrow effect for the MAP1B cohort only."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    gain = parameter(2, nonnegative=True)
    phosphorylate = cycle(rate=activity * kinase * free * atp,
                          per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)
    bind = cycle(rate=gain * scaffold.permit.association * marked * cap,
                 per_cycle=[move(1, marked, occupied), spend(1, cap)])
    release = cycle(rate=scaffold.permit.dissociation * occupied,
                    per_cycle=[move(1, occupied, marked), form(1, cap)])


active = cell.stock(cytosol, "active_camk1_cam", U)
marked = cell.stock(cytosol, "phospho_eif4g3", U)
occupied = cell.stock(cytosol, "map1b_phospho_eif4g3_cap", U)
parts: tuple[Component, ...] = (
    CaMKIRecruitment(kinase=active, free=scaffold.free, marked=marked, cap=cap.cap,
                     occupied=occupied, atp=atp_c, adp=adp_c),
    scaffold.ScaffoldStart(template=occupied, available=tr.free,
                           engaged=cap.engaged).named("map1b_p_eif4g3_start"),
    synthesis(active, 0 * U / T, source="Only an optional preactivated kinase pulse."),
    degradation(active, 0.1 / T, source="Assume 10 T active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U, occupied: 0 * U}
