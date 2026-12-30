'Human Complex Portal CPX-2431, complex-9606.tsv line 2218. LKB1-STRAD-MO25 serine/threonine protein kinase complex, CAB39L-STRADA variant. STK11 Q15831 x1, STRADA Q7RTN6 x1, CAB39L Q9H9S4 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 19892943.'

# Only the complete STK11, STRADA and CAB39L trimer primes AMPK. All three noncanonical
# variants are inferred by paralogy. Count one STK11 per occupied trimer. Do not draw from the
# preassembled STRADA-CAB39 cohort or assign activity to the binary precursor.
# Assume the trimer can activate the same alpha2-beta2-gamma1 AMPK substrate as the canonical
# kinase. Retain the kinase and transfer one phosphate from ATP to AMPK, returning ADP. Borrow
# gamma1 AMP enhancement from l05_gamma1 (PMIDs 17873408 and 26542978). There is no measured
# paralog-specific rate or assumption of equal isoform expression.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume encounter limitation at 1 U combined input per contact. This effective law describes
# availability without establishing a binding affinity.
# Assume equal initial availability, supply and first-order free-chain loss for STK11, STRADA,
# CAB39L. Bound copies are protected from free-chain turnover.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_gamma1 as ampk
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Contact(Component):
    source = 'Human Complex Portal CPX-2431, complex-9606.tsv line 2218. LKB1-STRAD-MO25 serine/threonine protein kinase complex, CAB39L-STRADA variant. STK11 Q15831 x1, STRADA Q7RTN6 x1, CAB39L Q9H9S4 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 19892943. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    scale = parameter(1 * U, within=(0.05, 5))
    bind = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


stk11 = cell.stock(cytosol, "free_stk11", U)
strada = cell.stock(cytosol, "free_strada", U)
cab39l = cell.stock(cytosol, "free_cab39l", U)
binary = cell.stock(cytosol, "cpx_2431_binary", U)
complete = cell.stock(cytosol, "cpx_2431_complete", U)
parts: tuple[Component, ...] = (
    Access(pool=stk11).named("cpx_2431_stk11_access"),
    synthesis(stk11, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(stk11, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=strada).named("cpx_2431_strada_access"),
    synthesis(strada, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(strada, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=cab39l).named("cpx_2431_cab39l_access"),
    synthesis(cab39l, 0.05 * U / T,
              source="Assumed mature free-chain supply in U/T including localization."),
    degradation(cab39l, 0.05 / T,
                source="Assumed loss in 1/T on the unbound chain."),
    Access(pool=binary).named("cpx_2431_binary_access"),
    Contact(left=stk11, right=strada, joined=binary).named("cpx_2431_binary_contact"),
    Contact(left=binary, right=cab39l, joined=complete,
            on_rate=0.2 / (U * T)).named("cpx_2431_complete_contact"),
    ampk.GammaOneActivation(upstream=complete, latent=ampk.latent, active=ampk.active,
                            atp=ampk.atp_c, adp=ampk.adp_c, amp=ampk.amp,
                            priming=0.1 / (U * U * T)).named("cpx_2431_prime"),
)
start: dict[Stock, Quantity] = {
    stk11: 0.5 * U,
    strada: 0.5 * U,
    cab39l: 0.5 * U,
    binary: 0 * U,
    complete: 0 * U,
}
