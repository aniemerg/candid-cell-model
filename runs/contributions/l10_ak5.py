"""Optional neuronal AK5 activity alongside AK1 and CMPK1.

Q9Y6K8, PMID 19647735 human AK5 domain assays support AMP and CMP
as acceptors with ATP. Count full-length molecules and pool turnover
of both catalytic domains into one effective maximum. Assume negligible
GTP competition in this pulse. Preserve total
adenosine and cytidine separately and all bound phosphate. CMP salvage
can now change the ADP signal while competing with NT5C3A.

MAR07802 RHEA:78314. Retain separate deoxyadenylate counts as
two RNR-derived dADP become dAMP for AK1 and dATP for RRM1 feedback.
Assume unit isolated quotient, same 1 U scales and one tenth the
paired substrate weight of riboadenylates for both directions.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l02_rrm1 import datp
from runs.contributions.l05_txnrd1 import dadp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ak1 import damp
from runs.contributions.l06_st6galnac2 import cytosolic_cmp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_srd5a3 import cdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ak5Exchange(Component):
    source = (
        "Borrow AK1 0.3/T maximum and unit equilibrium ratios. "
        "Assume common 1 U binding scales with buffered Mg. "
        "Alternative pairs occupy the same effective sites."
    )
    enzyme: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    cdp: Stock = reads_amount(U)
    damp: Stock = reads_amount(U)
    dadp: Stock = reads_amount(U)
    datp: Stock = reads_amount(U)
    turnover = parameter(0.3 / T, nonnegative=True)
    weight = parameter(0.1, nonnegative=True)
    _load = (1 * U + amp + cmp) * (1 * U + atp) + adp * (adp + cdp)
    _scale = turnover * enzyme / (_load + weight * (damp * datp + dadp * dadp))
    split = cycle(rate=_scale * weight * dadp * dadp,
                  per_cycle=[spend(2, dadp), form(1, damp), form(1, datp)], publish_extent=True)
    restore = cycle(rate=_scale * weight * damp * datp,
                    per_cycle=[spend(1, damp), spend(1, datp), form(2, dadp)], publish_extent=True)
    charge_amp = cycle(rate=_scale * atp * amp,
                       per_cycle=[spend(1, atp), spend(1, amp), form(2, adp)], publish_extent=True)
    recover_atp = cycle(rate=_scale * adp * adp,
                        per_cycle=[spend(2, adp), form(1, atp), form(1, amp)], publish_extent=True)
    charge_cmp = cycle(rate=_scale * atp * cmp,
                       per_cycle=[move(1, atp, adp), move(1, cmp, cdp)], publish_extent=True)
    recover_cmp = cycle(rate=_scale * adp * cdp,
                        per_cycle=[move(1, adp, atp), move(1, cdp, cmp)], publish_extent=True)


active = cell.stock(cytosol, "active_full_length_ak5", U)
parts: tuple[Component, ...] = (
    Ak5Exchange(enzyme=active, amp=amp, adp=adp_c, atp=atp_c, cmp=cytosolic_cmp, cdp=cdp,
                damp=damp, dadp=dadp, datp=datp),
    Access(pool=damp).named("cytosolic_damp_access"),
    synthesis(active, 0 * U / T, source="Optional AK5-positive pulse."),
    degradation(active, 0.1 / T, source="Assume 10 T mean active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
