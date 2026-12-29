"""Compare SR recovery and DWORF binding at fixed total starting pump.
Each bound SERCA2a counts once with one S100A1 dimer. Retain the PLN
shift and charge one ATP per two calcium ions transferred to shared SR.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l10_serca as sr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CardiacAssociation(Component):
    source = (
        "PMID 12804600 human myocardium calcium-dependent association "
        "with SERCA2a and PLN. Assume one dimer per pump, excluding "
        "other bound cohorts. Approximate rapid calcium sensing with "
        "negligible depletion, borrowing SERCA 0.5 U half-response. "
        "Assume 1/(U T) limiting association and 2 T dwell."
    )
    dimer: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=encounter * dimer * pump * calcium / (0.5 * U + calcium),
                 per_cycle=[move(1, pump, bound), spend(1, dimer)])
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, pump), form(1, dimer)])


class AssistedRefill(sr.CalciumRecovery):
    source = (
        "doi:10.1016/j.jacc.2011.03.054 human cardiac SR vesicles "
        "support increased pump activity. Transfer only direction. "
        "Assume modest 25% turnover increment from 0.4 to 0.5/(U T) "
        "while associated. Keep l10_serca calcium dependence, PLN "
        "inhibition and stoichiometry. No change to PLN phosphorylation."
    )


free = cell.stock(cytosol, "sr_available_s100a1_dimer", U)
bound = cell.stock(cytosol, "sr_s100a1_serca2a", U)
parts: tuple[Component, ...] = (
    CardiacAssociation(dimer=free, pump=sr.serca, calcium=sr.calcium, bound=bound),
    AssistedRefill(active=bound, inhibitor=sr.monomer, free=sr.calcium, stored=sr.stored,
                   atp=sr.atp_c, adp=sr.adp_c, pi=sr.phosphate_c, turnover=0.5 / (U * T)),
    Access(pool=free).named("s100a1_recruitment_or_loss"),
    synthesis(free, 0 * U / T, source="Optional cardiac dimer pulse."),
    degradation(free, 0.02 / T, source="Borrow DWORF 50 T free lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
