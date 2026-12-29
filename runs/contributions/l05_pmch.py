"""P20382 PMCH. MCH-occupied MCHR1 also recruits Gq, beside its Gi branch.

The PMCH product melanin-concentrating hormone (MCH) is secreted and
arrives from outside as the l01_mchr2 pulse. This cell does not make
it. Two routes already exist: MCHR2 to the BDKRB2 phospholipase C rule
(l01_mchr2) and MCHR1 to Gi2 exchange (l01_mchr1, which left other
couplings out).

Distinct step added here. The UniProt function lead states that MCH
activates G(i/o)- and G(q/11)-dependent pathways. Hawes et al. 2000
(Endocrinology 141:4524, cells expressing the cloned receptor now
called MCHR1) reported cAMP inhibition together with phosphoinositide
and calcium responses that were not fully pertussis toxin sensitive,
read as coupling to Gi, Go and Gq.

Recruited partner: Gq-GDP from the single resting pool of l09_mrgprx4.
Released: Gq-GTP into that module's PLC route, with one GTP exchanged
for GDP. Second step affected: resting Gq left for the other Gq
receptors falls while MCH sits on MCHR1, and PLC sees Gq-GTP without
any MCHR2. The MCH-MCHR1 complex acts as the exchange catalyst for
both branches and is retained, as in the Gi rule. Conditional on a
supplied MCHR1 cohort, which starts empty.

Compare l09_mrgprx4 PLC extent and resting Gq at equal MCH across
MCHR1 input, with the Gq coupling at zero and at its default. No new
stock. Illustrative, untested.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_mchr1 import bound
from runs.contributions.l09_mrgprx4 import active, resting
from runs.contributions.l10_cyclase import gdp, gtp


class MchGqBranch(Component):
    source = (
        "P20382 GO:0007186, Endocrinology 141:4524. No potency is "
        "converted from those assays. Borrowed: the 1/(U² T) exchange "
        "form at unit complex, Gq and GTP used for the Gi branch. "
        "Assumed: Gq coupling at one quarter of that scale, a weaker "
        "secondary branch. The ratio is not fitted. G protein access is "
        "allocated by the l09_mrgprx4 policy on resting Gq."
    )
    complex_: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    coupling = parameter(0.25 / (U * U * T), nonnegative=True)
    exchange = cycle(rate=coupling * complex_ * inactive * donor,
                     per_cycle=[move(1, inactive, engaged), move(1, donor, displaced)],
                     publish_extent=True)


branch = MchGqBranch(
    complex_=bound, inactive=resting, engaged=active, donor=gtp, displaced=gdp,
).named("l05b_mch_mchr1_gq_exchange")
parts: tuple[Component, ...] = (branch,)
start: dict[Stock, Quantity] = {}
