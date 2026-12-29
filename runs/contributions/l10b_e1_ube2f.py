"""R-HSA-8951766. Only a doubly loaded NEDD8 E1 can hand NEDD8 to
UBE2F, so the second NEDD8 in the adenylation site gates E2 charging.

Reactome takes NEDD8-UBA3:NAE1:NEDD8 plus AcM-UBE2F to their complex in
the cytosol, and explains that the E1 is competent for either E2 only
when it carries one NEDD8 thioester-linked to the catalytic cysteine and
a second bound in the adenylation site, at which point the ubiquitin-fold
domain of NAE1 reorients and, with the adenylation domain, forms a
cryptic E2-binding site.

What was measured. Huang et al. 2007 (Nature 445:394-8, PMID 17220875)
solved a trapped NEDD8 activation complex holding the heterodimeric E1
APPBP1-UBA3, two NEDD8 molecules with one thioester-linked to the E1 and
one noncovalently associated for adenylation, a catalytically inactive
Ubc12 and MgATP. Both E2 binding sites depend on NEDD8 being
thioester-linked to the E1: one is unmasked by a large E1 conformational
change, the other is contributed by the thioester-bound NEDD8 itself.
After transfer to the E2, reversion to the other E1 conformation
releases the charged E2. Huang et al. 2004 (Nat Struct Mol Biol
11:927-35, PMID 15361859) had shown this E1-E2 interaction is required
for optimal conjugation. Huang et al. 2009 (PMID 19250909), already the
basis of l09_ube2f, assigns UBE2F to CUL5:RBX2 and UBE2M to the
RBX1-containing cullins.

What this changes in the cell. l10_uba3 builds the E1 from NAE1 and UBA3
and activates mature NEDD8 onto it, counting occupied sites as
e1_activated_nedd8 while stating that it ignores the second adenylate
binding. l09_ube2f then charged UBE2F in one lumped step that spent one
occupied site and one free E2. That step is the approximation this
replaces, because the measured requirement is that the site be doubly
loaded. The lumped step is removed from l09_ube2f and UBE2F charging now
has its single owner here. UBE2M charging in l09_ube2m is its own event
and is untouched.

The resolved route keeps the ledger. Loading the adenylation site takes
one mature NEDD8 and one ATP, giving AMP and pyrophosphate, which is the
same cost per modifier l10_uba3 charges for the thioester and the
adenylation chemistry the trapped complex shows in progress. Charging
the E2 then consumes one free UBE2F and one adenylation-site NEDD8 and
forms one NEDD8-UBE2F: the old thioester goes to the E2 and the
adenylation-site NEDD8 becomes the new thioester, so the occupied-site
count l10_uba3 maintains is unchanged and the site is simply left with
an empty adenylation pocket. Every NEDD8 is accounted for, and no E1
site is double counted, because the adenylation-site state can never
exceed the occupied-site count.

Which free partner becomes limiting, and what sees it. Mature free
NEDD8, which l10_uba3 also activates onto the E1 and which NUB1 holds,
all through the one access policy l09_nub1 owns. Filling the adenylation
site now draws on that pool a second time per transfer, so the whole
cascade is twice as sensitive to NEDD8 supply as the lumped step was,
and UBE2F charging stops outright when the pool empties even though
occupied E1 sites remain. Free UBE2F is the other limit, shared with its
own idle retirement. Downstream, CUL5:RBX2 neddylation in l09_ube2f and
the CUL9 route in l09_cul9 both read the charged E2, and the COP9-facing
pools follow from there.

Counts. One E1 site may carry one thioester NEDD8 and one adenylation
NEDD8. One ATP to AMP and pyrophosphate per NEDD8 entering the
adenylation site. One NEDD8 per charged E2. Magnesium is buffered and
the back reaction with pyrophosphate is ignored, as in l10_uba3.

Optional context. With the existing E1 cohort and a mature NEDD8 pulse,
compare charged UBE2F and neddylated CUL5:RBX2 against the NEDD8 supply,
and lower the supply to see charging stop while occupied E1 sites
persist. Implemented from the equations and parse-checked only. No run
has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l09_senp8 import mature
from runs.contributions.l09_ube2f import free as free_ube2f, loaded as nedd8_ube2f
from runs.contributions.l09_ube2m import donor
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdenylationSiteLoading(Component):
    source = (
        "R-HSA-8951766, NAE1 Q13564 with UBA3 Q8TBC4 and NEDD8 Q15843. "
        "Measured, PMID 17220875: the trapped complex carries a second "
        "NEDD8 noncovalently associated for adenylation alongside the "
        "thioester-linked one, with MgATP. Borrowed from l10_uba3, which "
        "owns the thioester step for the same E1: one ATP to AMP and "
        "pyrophosphate per modifier, the 1/T maximum per available site, "
        "the 0.95 U NEDD8 and 1.03 U ATP occupancy midpoints from the "
        "PMID 12740388 apparent Km values of 0.95 micromolar NEDD8 and "
        "103 micromolar ATP at its assumed 1 micromolar and 100 "
        "micromolar per U, and its stated neglect of the back reaction "
        "with pyrophosphate, which is why no release step is given here. "
        "Assumed: the adenylation site fills independently of which E2 "
        "will arrive, and the site count available is the occupied-site "
        "count less those already doubly loaded, so a site can never hold "
        "two adenylation-site modifiers. The occupied-site stock is read "
        "and never spent here, which leaves the l10_uba3 occupancy "
        "accounting untouched. Not modeled: magnesium, the reverse "
        "adenylate transfer, and the conformational states themselves."
    )
    occupied: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    load = cycle(
        rate=turnover * downhill.of(occupied, second) * free / (0.95 * U + free)
        * atp / (1.03 * U + atp),
        per_cycle=[spend(1, atp), spend(1, free), form(1, second), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


class GatedE2Charging(Component):
    source = (
        "R-HSA-8951766 and the transfer it leads to, UBE2F Q969M7. "
        "Measured, PMID 17220875: both E2 binding sites depend on the "
        "thioester-linked NEDD8, one unmasked by an E1 conformational "
        "change and one contributed by that NEDD8, and the charged E2 is "
        "released when the E1 reverts. Measured, PMID 15361859: this "
        "E1-E2 interaction is required for optimal conjugation, which is "
        "the ground for gating the transfer rather than letting a free E2 "
        "take NEDD8 from any occupied site. Borrowed: the 1/(U T) "
        "charging scale of the l09_ube2m step this replaces for UBE2F, so "
        "the only change is which E1 state sets the rate. What the single "
        "step absorbs: docking, transthiolation and the conformational "
        "reversion that releases the product, which the structures "
        "separate but for which no individual rate is reported. Assumed: "
        "the adenylation-site NEDD8 becomes the new thioester in the same "
        "step, so the occupied-site count does not change and only the "
        "adenylation pocket empties. Reactome's E2 is the N-terminally "
        "acetylated form; this cell holds one UBE2F pool, taken as that "
        "form on the ground that the modification is co-translational, "
        "and the DCN1-family readers of the acetyl group are not here."
    )
    free: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    rate_constant = parameter(1 / (U * T), nonnegative=True)
    accept = cycle(
        rate=rate_constant * free * second,
        per_cycle=[spend(1, free), spend(1, second), form(1, charged)],
        publish_extent=True,
    )


# One new stock, declared and started here only: occupied E1 sites that
# also carry a NEDD8 in the adenylation site. The E1 occupancy stock and
# the E1 itself stay with l10_uba3 and l09_ube2m, mature NEDD8 with
# l09_senp8 under the l09_nub1 policy, free and charged UBE2F with
# l09_ube2f under its own policies, and ATP, AMP and pyrophosphate with
# l10_exchange and l05_dtd1. The charging below and the UBE2M charging of
# l10b_e1_ube2m both spend the new stock, so this file, as its owner,
# carries its one share policy and the two E2s are rationed against each
# other in proportion to their demand.
second = cell.stock(cytosol, "e1_adenylation_site_nedd8", U)
parts: tuple[Component, ...] = (
    AdenylationSiteLoading(occupied=donor, second=second, free=mature, atp=atp_c, amp=amp,
                           ppi=ppi).named("l10b_e1_adenylation_site_loading"),
    GatedE2Charging(free=free_ube2f, second=second,
                    charged=nedd8_ube2f).named("l10b_gated_ube2f_charging"),
    Access(pool=second).named("l10b_e1_adenylation_site_access"),
)
# No adenylation-site modifier before mature NEDD8 is available.
start: dict[Stock, Quantity] = {second: 0 * U}
