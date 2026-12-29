"""Connect the gamma2 AMPK energy response to RRN3 and Pol I.

OPM-Q9UGJ0-Q9NYV6. PMID 19815529 supports AMPK transfer to S635
and weaker SL1 interaction. Choose active alpha1-beta1-gamma2
with catalytic alpha1. Gamma2 supplies the nucleotide response,
with ADP protection retained only in l10_ampk. Nuclear exposure
is assumed rapid. Isoform preference and effective rate unknown.

At fixed total active AMPK compare gamma2 with gamma3 during a
transient AMP rise. Follow SL1-eligible Pol I and 47S production.
Only unmodified free and paired RRN3 compete for phosphate here.
One ATP becomes ADP per transition to a shared marked state.
The existing gamma1 and gamma3 branches cannot mark that state
again and neither releases polymerase by phosphorylation alone.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l05_ampk_eef2k import AMPKInput
from runs.contributions.l07_rrn3_ampk import r, marked, paired
from runs.contributions.l10_ampk import active, atp_c, adp_c, amp


class Rrn3GammaTwo(AMPKInput):
    source = "Borrow gamma2 eEF2K 0.4/(U² T) and AMP gain as in PMID 26542978 comparison."


parts: tuple[Component, ...] = tuple(
    Rrn3GammaTwo(trimer=active, kinase=x, marked=y, atp=atp_c, adp=adp_c,
                 signal=amp, boost=9).named("rrn3_gamma2_" + label)
    for label, x, y in (("free", r.free, marked), ("pair", r.pair, paired))
)
start: dict[Stock, Quantity] = {}
