"""R-HSA-450463 assigns human S60/S186 to MK2. PMID 17133347
finds association of a TTP complex with a FOS instability element.
PMCID PMC3019984 supports impaired deadenylase recruitment despite
RNA binding. PMID 12748283 supports PARN stimulation in a cell-free
setting. Applying the recruitment effect to that branch on FOS is an
assumption. Take the limiting case of no recruitment by phospho-TTP.

Compare 0 and 1 U active MK2 on a supplied TTP pulse. Track KHSRP
competition for PARN and shortened FOS. Count one TTP per complex and
two phosphates on both modified forms. Ignore phosphatases for this
pulse. Borrow ARE exchange, 250 to 12 A shortening and unit-partner
1 T two-site transfer from FOS and AKT-dependent BRF1 processing.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import l04_brf1_akt as akt, l04_brf1_binding as fos, l04_brf1_mk2 as mk2
from runs.contributions import l04_ksrp_fos as decay, l10_exchange as energy
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TtpModification(akt.AKTResponse):
    source = "R-HSA-450463. Use active MK2 on bound TTP with two ATP returning two ADP."


class TtpRecruitment(decay.FosShortening):
    source = __doc__


free = cell.stock(cytosol, "available_zfp36", U)
bound = cell.stock(cytosol, "zfp36_fos", U)
modified = cell.stock(cytosol, "zfp36_ps60_ps186", U)
protected = cell.stock(cytosol, "zfp36_ps60_ps186_fos", U)
committed = cell.stock(cytosol, "parn_zfp36_fos", U)
parts: tuple[Component, ...] = (
    fos.AREBinding(cap=fos.message, partner=free, occupied=bound).named("ttp_fos_capture"),
    fos.AREBinding(cap=fos.message, partner=modified, occupied=protected).named("pttp_fos_capture"),
    fos.cap.CapAccess(cap=bound).named("ttp_fos_access"),
    TtpModification(kinase=mk2.active, substrate=bound, modified=protected,
                    atp=energy.atp_c, adp=energy.adp_c),
    TtpRecruitment(bound=bound, committed=committed, factor=free, parn=decay.k.parn,
                   inactive=decay.inactive, amp=decay.products.amp),
)
start: dict[Stock, Quantity] = {
    free: 0 * U, bound: 0 * U, modified: 0 * U, protected: 0 * U, committed: 0 * U,
}

parts = (*parts, *shared_draws(free))
