"""OPM-P54619-Q13621. PMID 17341212 rodent Ser126 and
PMC3114804 human Ser130 as in l08_nkcc2. PRKAG1 senses AMP.
The catalytic alpha subunit transfers phosphate. Reuse active
alpha2-beta2-gamma1 made through l12_ampk_assembly and l05_gamma1.
OPM-Q9UGJ0-Q13621 adds the already active alpha1-beta1-gamma2
cohort from l10_ampk, conditional on a tubular substrate pulse.
PRKAG2 similarly controls its catalytic partner through AMP.
PMID 26542978 supports gamma2 activation at 5 mM ATP in isolated
complexes. Borrow the same ceiling from l10_ampk. Compare matched
active amounts with gamma3 for an allosteric effect at fixed ATP.
This is an optional isoform comparison, not an estimate of native
renal subunit composition.

At matched Thr105-only input compare tubular Na uptake and ROMK
recycling between gamma1 and gamma3 pulses as AMP rises. One
Ser130 mark consumes one ATP. Include retired protomers and count
the original Thr105 mark in both substrate and product.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_ampk import active as gamma2
from runs.contributions.l05_gamma1 import active, amp
from runs.contributions.l08_nkcc2 import thr_only, nkcc2, atp_c, adp_c


class AmpResponsiveMark(Component):
    source = (
        "PMID 26542978 gamma1 allostery at 5 mM ATP. Borrow 10-fold "
        "limit and AMP competition from l05_gamma1 and 0.4/(U² T) "
        "basal activity from the gamma3 comparison. Buffer Mg and H."
    )
    trimer: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    gain = parameter(9, nonnegative=True)
    _response = 1 + gain * nucleotide / (nucleotide + 0.5 * U + donor)
    mark = cycle(rate=activity * trimer * single * donor * _response,
                 per_cycle=[move(1, single, double), move(1, donor, spent)], publish_extent=True)


parts: tuple[Component, ...] = (
    AmpResponsiveMark(trimer=active, single=thr_only, double=nkcc2,
                            nucleotide=amp, donor=atp_c, spent=adp_c).named('nkcc2_gamma1'),
    AmpResponsiveMark(trimer=gamma2, single=thr_only, double=nkcc2,
                      nucleotide=amp, donor=atp_c, spent=adp_c).named('nkcc2_gamma2'),
)
start: dict[Stock, Quantity] = {}
