"""Which step carries calcineurin's negative effect on tau: the named sites.

P63098 (PPP3R1) against P10636 (MAPT). The signed relationship is
negative, and the physiological step behind it is dephosphorylation:
the regulatory subunit does nothing to tau itself, it holds the
calcineurin holoenzyme that takes phosphate off. The cell already
carries that step once. l01_tau_calcineurin resets the single MARK1
repeat mark with the mobile PPP3R1-calmodulin holoenzyme of l02_akap5,
citing PMID 12064514, and l05_ppp3r1 carries the regulatory subunit's
own calcium loading. So the contact, the enzyme and one substrate are
present and none of them is reimplemented here.

The distinct step still missing. The other two records of this
relationship name sites, and those sites are in the cell with no reset
at all. PMID 8720139 (Yamamoto et al. 1995, J Biochem 118:1224-1231;
fetal tau and paired-helical-filament tau with site-specific
antibodies and peptide mapping) reports calcineurin removing
phosphoserine 199, 202, 396 and 413 and phosphothreonine 231, places
serine 235 among its sites by peptide mapping, and separates serine
422, which PP2A and calcineurin dephosphorylate and PP1 does not.
PMID 2987415 (Goto et al. 1985, J Neurochem 45:276-283; brain enzyme
in vitro) found the action on tau not site-specific by peptide
mapping, with half-maximal activation near 16 nM calmodulin, a Km of
roughly 1 to 3 micromolar and a Vmax of 0.4 to 1.7 micromoles per
milligram per minute.

Three sites get their reset. The Thr231 and Ser235 marks that CDK5 and
GSK3B place in l01_cdk5_tau, and the Ser422 mark that TTBK1 places in
l01_ttbk1, are all written and never removed, so tau in those states
is stuck. Each is named in PMID 8720139. Adding the three resets turns
three one-way marks into cycles: the kinase side spends ATP, this side
releases one phosphate per mark to the shared cytosolic pool, and tau
returns along the same route it came. The doubly marked form loses
Thr231 first and arrives at the Ser235 state, which then loses Ser235
and arrives at bare tau, which is the order the writing step implies
and the only one the records distinguish.

What changes for a downstream partner. l01_cdk5_tau already gives the
marked forms a binding penalty on the microtubule lattice, 0.9 of
basal capture with Ser235 and 0.6 with both marks. Removing the marks
returns that tau to full capture, so bare tracks, lattice tau and the
MAP7D2 capture and PACSIN1 pairing that read the same pools all move
with calcineurin activity. Running the other way, tau coming back to
the bare pool is substrate for MARK1, MARK3, CDK5 and TTBK1 again, so
the cycle is closed rather than a drain. The enzyme is a catalyst here
and is retained, as in l01_tau_calcineurin, so the same finite
activated cohort now serves four marks and they compete for it; that
competition is the main thing this change makes visible.

What is not claimed. The remaining sites of PMID 8720139, serines 199,
202, 396 and 413, have no counterpart in the cell and no reset is
invented for them. The PP1 and PP2A contrast is recorded and not
modeled, because neither phosphatase has a tau route here; if one is
added, Ser422 is the site where the two must differ. The resistance of
unsolubilized filament tau to dephosphorylation is a disease-state
observation with no counterpart in this cell and is left out, as is
the MAP2 and tubulin activity of PMID 2987415, which would need
substrate pools that do not exist. None of the kinetics above is
converted: the Km, Vmax and calmodulin midpoint are in units this cell
does not carry, and converting them would need a volume and a tau
concentration that no record here supplies.

Units and provenance. Measured: the sites and the PP1 contrast (PMID
8720139); the non-site-specific action and its kinetics (PMID
2987415); the calcineurin-sensitive tau signal in PC12 and SH-SY5Y
(PMID 12064514, through l01_tau_calcineurin). Borrowed: the whole
TauRecovery step of l01_tau_calcineurin, reused by subclass, which
takes its 1/(U T) activity from the l02_akap5 NFAT reporter rate at
low substrate occupancy and releases one phosphate per mark. Assumed:
equal activity at all three sites, which PMID 2987415 supports in
direction by finding no site preference and which the first record
does not resolve into rates; and the Thr231-before-Ser235 order of
removal. All three resets share one rate, so a revision to
l01_tau_calcineurin reaches every site at once.

Illustrative comparison, not a prediction. At fixed CDK5, GSK3B and
TTBK1 input, compare the marked pools, bare tau, lattice tau and
phosphate released with the mobile holoenzyme at 0 and at the value
l01_tau_calcineurin uses, and then with the MARK1 mark supplied as
well, to see the four substrates compete for one cohort. Implemented
and parse-checked only; not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cdk5_tau import double, primed
from runs.contributions.l01_tau_calcineurin import TauRecovery, mobile, phosphate_c
from runs.contributions.l01_ttbk1 import marked as pser422
from runs.contributions.l07_mark1 import tau


class SiteReset(TauRecovery):
    source = (
        "PMID 8720139 names phosphothreonine 231 and phosphoserine 422 "
        "as calcineurin sites and places serine 235 among them by "
        "peptide mapping; PMID 2987415 found no site preference on tau. "
        "Reuse the l01_tau_calcineurin step unchanged: the same mobile "
        "PPP3R1-calmodulin holoenzyme, its 1/(U T) activity borrowed "
        "from the l02_akap5 reporter rate at low substrate occupancy, "
        "one phosphate released per mark to the shared cytosolic pool, "
        "and the enzyme retained. Assume equal activity at each site, "
        "which the second record supports in direction only. No "
        "conversion of the reported Km, Vmax or calmodulin midpoint, "
        "and no PP1 or PP2A route, which the cell does not have."
    )


parts: tuple[Component, ...] = (
    # Every pool touched here is policed by its owner: the doubly marked form
    # and the Ser235 form by l01_cdk5_tau, bare tau and the holoenzyme by
    # their own owners, and the Ser422 form has this one claim. This file
    # declares no stock, adds no policy, and adds no supply or loss: it only
    # gives three existing marks the reset the cited record supports.
    SiteReset(enzyme=mobile, substrate=double, free=primed,
              pi=phosphate_c).named("l12b_tau_pt231_reset"),
    SiteReset(enzyme=mobile, substrate=primed, free=tau,
              pi=phosphate_c).named("l12b_tau_ps235_reset"),
    SiteReset(enzyme=mobile, substrate=pser422, free=tau,
              pi=phosphate_c).named("l12b_tau_ps422_reset"),
)
# Count each tau once across bare, Ser235, Ser235+Thr231, Ser422, the MARK1
# repeat mark and both lattice-bound forms, and one phosphate released per
# mark removed against the ATP spent by the kinases that wrote it.
start: dict[Stock, Quantity] = {}
