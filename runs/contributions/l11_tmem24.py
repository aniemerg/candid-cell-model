"""At fixed ER PI and TMEM24 compare surface PI4KA supply across
DAG-bound PKC and mobile calcineurin pulses. Include one PI per
loaded carrier, one phosphate per detached molecule. TMEM24 remains
ER anchored throughout.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_tau_calcineurin import TauRecovery, mobile, phosphate_c
from runs.contributions.l06_sdc4_pkca import loaded as pkc
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_scp2 import er_pi, surface, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CorticalTransfer(Component):
    source = (
        "O14523 PMID 28209843 beta-cell ER-PM PI transfer and "
        "phosphoregulated localization. Assume a forward PI gradient "
        "maintained by PI4KA, one carrier pocket and no counterlipid. "
        "Borrow SCP2 1 T unit capture and delivery. Hypothesize "
        "DAG-bound PRKCA access only to empty contacts, one effective "
        "phosphate causing disengagement. Use 1 T transfer at unit "
        "ATP and active kinase as for cortical fascin."
    )
    contact: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    detached: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    mark = parameter(1 / (U * U * T), nonnegative=True)
    take = cycle(rate=capture * contact * donor, per_cycle=[move(1, contact, loaded), spend(1, donor)])
    give = cycle(rate=release * loaded, per_cycle=[move(1, loaded, contact), form(1, acceptor)],
                 publish_extent=True)
    detach = cycle(rate=mark * kinase * contact * atp,
                   per_cycle=[move(1, contact, detached), move(1, atp, adp)], publish_extent=True)


class ContactReturn(TauRecovery):
    source = (
        "Assume mobile PPP3CB holoenzyme resets TMEM24 at the "
        "1/(U T) tau scale and rapid rebinding follows. Buffer water."
    )


contact, loaded, marked = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_pm_tmem24", "er_pm_tmem24_pi", "er_phospho_tmem24",
))
parts: tuple[Component, ...] = (
    CorticalTransfer(contact=contact, loaded=loaded, detached=marked, donor=er_pi,
                     acceptor=surface, kinase=pkc, atp=atp_c, adp=adp_c),
    ContactReturn(enzyme=mobile, substrate=marked, free=contact, pi=phosphate_c),
    Access(pool=contact).named("tmem24_access"),
    synthesis(contact, 0 * U / T, source="Optional TMEM24 cohort."),
    degradation(contact, 0.05 / T, source="Assume 20 T lifetime of empty contacts only."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
