'Human Complex Portal CPX-2868, complex-9606.tsv line 2434. LKB1-STRAD-MO25 serine/threonine protein kinase complex, CAB39-STRADB variant. STK11 Q15831 x1, STRADB Q9C0K7 x1, CAB39 Q9Y376 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 19892943.'

# Only the complete STK11, STRADB and CAB39 trimer primes AMPK. All three noncanonical variants
# are inferred by paralogy. Count one STK11 per occupied trimer. Do not draw from the
# preassembled STRADA-CAB39 cohort or assign activity to the binary precursor.
# Assume the trimer can activate the same alpha2-beta2-gamma1 AMPK substrate as the canonical
# kinase. Retain the kinase and transfer one phosphate from ATP to AMPK, returning ADP. Borrow
# gamma1 AMP enhancement from l05_gamma1 (PMIDs 17873408 and 26542978). There is no measured
# paralog-specific rate or assumption of equal isoform expression.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume encounter limitation at 1.5 U combined input per contact. This effective law describes
# availability without establishing a binding affinity.
# Assume equal initial availability, supply and first-order free-chain loss for STRADB, CAB39.
# Bound copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_gamma1 as ampk
from runs.contributions.bl_cpx_2431 import stk11 as stk11
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-2868, complex-9606.tsv line 2434. LKB1-STRAD-MO25 serine/threonine protein kinase complex, CAB39-STRADB variant. STK11 Q15831 x1, STRADB Q9C0K7 x1, CAB39 Q9Y376 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 19892943. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.35 / (U * T), nonnegative=True)
    off_rate = parameter(0.08 / T, nonnegative=True)
    scale = parameter(1.5 * U, within=(0.05, 5))
    bind = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


stradb = cell.stock(cytosol, "free_stradb", U)
cab39 = cell.stock(cytosol, "free_cab39", U)
binary = cell.stock(cytosol, "cpx_2868_binary", U)
complete = cell.stock(cytosol, "cpx_2868_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=stradb).named("cpx_2868_stradb_access"),
    synthesis(stradb, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(stradb, 0.02 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=cab39).named("cpx_2868_cab39_access"),
    synthesis(cab39, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(cab39, 0.02 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=binary).named("cpx_2868_binary_access"),
    Contact(left=stk11, right=stradb, joined=binary).named("cpx_2868_binary_contact"),
    Contact(left=binary, right=cab39, joined=complete,
            on_rate=0.18 / (U * T)).named("cpx_2868_complete_contact"),
    ampk.GammaOneActivation(upstream=complete, latent=ampk.latent, active=ampk.active,
                            atp=ampk.atp_c, adp=ampk.adp_c, amp=ampk.amp,
                            priming=0.08 / (U * U * T)).named("cpx_2868_prime"),
)
start: dict[Stock, Quantity] = {
    stradb: 0.5 * U,
    cab39: 0.5 * U,
    binary: 0 * U,
    complete: 0 * U,
}
