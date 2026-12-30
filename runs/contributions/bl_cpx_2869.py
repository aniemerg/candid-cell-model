'Human Complex Portal CPX-2869, complex-9606.tsv line 2435. LKB1-STRAD-MO25 serine/threonine protein kinase complex, CAB39L-STRADB variant. STK11 Q15831 x1, STRADB Q9C0K7 x1, CAB39L Q9H9S4 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 19892943.'

# Only the complete STK11, STRADB and CAB39L trimer primes AMPK. All three noncanonical
# variants are inferred by paralogy. Count one STK11 per occupied trimer. Do not draw from the
# preassembled STRADA-CAB39 cohort or assign activity to the binary precursor.
# Assume the trimer can activate the same alpha2-beta2-gamma1 AMPK substrate as the canonical
# kinase. Retain the kinase and transfer one phosphate from ATP to AMPK, returning ADP. Borrow
# gamma1 AMP enhancement from l05_gamma1 (PMIDs 17873408 and 26542978). There is no measured
# paralog-specific rate or assumption of equal isoform expression.
# The reversible steps group whole chain equivalents. Each reverse event restores the two
# immediate inputs. The order and lifetimes of intermediates are illustrative. Rates use
# arbitrary amounts U and times T.
# Assume dilute encounters with rate proportional to both free inputs.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_gamma1 as ampk
from runs.contributions.bl_cpx_2431 import cab39l as cab39l
from runs.contributions.bl_cpx_2868 import binary as binary
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Contact(Component):
    source = 'Human Complex Portal CPX-2869, complex-9606.tsv line 2435. LKB1-STRAD-MO25 serine/threonine protein kinase complex, CAB39L-STRADB variant. STK11 Q15831 x1, STRADB Q9C0K7 x1, CAB39L Q9H9S4 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 19892943. Reversible bookkeeping contacts, assumed rates in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    on_rate = parameter(0.2 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    bind = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, joined)], publish_extent=True,
    )
    split = cycle(
        rate=off_rate * joined,
        per_cycle=[spend(1, joined), form(1, left), form(1, right)], publish_extent=True,
    )


complete = cell.stock(cytosol, "cpx_2869_complete", U)
parts: tuple[Component, ...] = (
    Contact(left=binary, right=cab39l, joined=complete).named("cpx_2869_complete_contact"),
    ampk.GammaOneActivation(upstream=complete, latent=ampk.latent, active=ampk.active,
                            atp=ampk.atp_c, adp=ampk.adp_c, amp=ampk.amp,
                            priming=0.05 / (U * U * T)).named("cpx_2869_prime"),
)
start: dict[Stock, Quantity] = {
    complete: 0 * U,
}
