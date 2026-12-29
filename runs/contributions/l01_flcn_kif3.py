"""PMID 27072130. Flow-responsive epithelial FLCN recruits
LKB1 to primary cilia and supports basal-body AMPK activation.
KIF3A cargo-domain binding is observed. Motor-assisted positioning
is a hypothesis. Supply only the flow-responsive mobile fraction,
separate from lysosomal FLCN:FNIP. Vary shared kinesin availability
and compare MARK3 priming and active AMPK at equal LKB1.

Count one FLCN per new state, one motor during transport and one
LKB1 complex while localized. Released active AMPK retains one Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_gamma1 import GammaOneActivation, upstream, active, atp_c, adp_c, amp
from runs.contributions.l08_kif3 import motor
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CiliaryLkbRecruitment(Component):
    source = (
        "Assume 1:1 loading, release at the ciliary base, and "
        "one active STRAD:MO25:LKB1 recruited per positioned FLCN. "
        "Assume 1 T unit encounters and transit, one ATP per motor "
        "step equivalent including return, 2 T kinase residence. "
        "Restrict to a short flow interval with stable FLCN deposition."
    )
    mobile: Stock = reads_amount(U)
    kinesin: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=bind * mobile * kinesin,
                 per_cycle=[move(1, mobile, cargo), spend(1, kinesin)])
    arrive = cycle(rate=transit * cargo * atp,
                   per_cycle=[move(1, cargo, base), form(1, kinesin), move(1, atp, adp), form(1, pi)])
    recruit = cycle(rate=bind * base * kinase,
                    per_cycle=[move(1, base, local), spend(1, kinase)], publish_extent=True)
    release = cycle(rate=off * local, per_cycle=[move(1, local, base), form(1, kinase)])


mobile, cargo, base, local, resident = states = tuple(cell.stock(cytosol, name, U) for name in (
    "flow_mobile_flcn", "kif3ab_kap3_flcn", "basal_flcn", "basal_flcn_lkb1_strad_mo25",
    "basal_body_inactive_ampk_a2b2g1",
))
# Allocate a separate resident fraction from total latent trimer input.
# Assume alpha2:beta2:gamma1, unchanged AMP sensitivity and prompt
# return to the active pool on Thr172 transfer. Reuse kinase turnover.
parts: tuple[Component, ...] = (
    CiliaryLkbRecruitment(mobile=mobile, kinesin=motor, cargo=cargo, base=base,
                          kinase=upstream, local=local, atp=atp_c, adp=adp_c, pi=phosphate_c),
    GammaOneActivation(upstream=local, latent=resident, active=active,
                       atp=atp_c, adp=adp_c, amp=amp).named("basal_body_ampk_activation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
