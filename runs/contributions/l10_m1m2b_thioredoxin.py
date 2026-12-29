"""R-HSA-111804. M1M2B can also take its electrons from thioredoxin.

Reactome gives the two holoenzyme forms and the two reductants as four
reactions. Three are now in this cell: thioredoxin on M1M2 (l05_txnrd1
for ADP, l10_rnr_udp for UDP, l05_rnr_gdp for GDP), glutaredoxin on M1M2
(l10_rnr_cdp_glrx) and glutaredoxin on M1M2B (l10_rrm2b). This is the
fourth. Without it the cell would imply that the p53-inducible form can
only run on glutathione, which is an artifact of the order these were
added, not something the evidence says.

What limits the step is the reduced thioredoxin pool, and with it NADPH:
this arm takes its dithiol from the same cohort the ADP, UDP and GDP
reductions draw on, so M1M2B now competes with all three for TXNRD1's
output rather than only with the glutathione branch for GSR's. The two
reductant systems meet at NADPH, so a p53-induced M1M2B cohort raises
reducing demand on both. Downstream the product is the same dCDP CMPK1
(l10_cmpk1) charges toward dCTP.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import oxidized, reduced
from runs.contributions.l10_cmpk1 import dcdp
from runs.contributions.l10_rrm2b import holo
from runs.contributions.l10_srd5a3 import cdp


class ThioredoxinCoupledReduction(Component):
    source = (
        "Measured: Reactome R-HSA-111804, 'RNR (M1M2B) reduces nucleotide "
        "diphosphates to deoxynucleotide diphosphates (thioredoxin)', with "
        "class I RNR chemistry (EC 1.17.4.1) and the same four references "
        "as its siblings. Pontarin et al. 2008 Proc Natl Acad Sci USA "
        "105:17801 (PMID 18997010) places the reduction in the cytosol, "
        "Eklund et al. 2001 Prog Biophys Mol Biol 77:177 (PMID 11796141) "
        "and Zhou et al. 2005 Mol Cancer Ther 4:1830 (PMID 16373698) cover "
        "the radical chemistry that the active-site amount absorbs. "
        "Borrowed: the M1M2B holoenzyme pool with its p53-dependent supply "
        "and its loss from l10_rrm2b; the thioredoxin dithiol and disulfide "
        "with their TXNRD1 regeneration from l05_txnrd1; the CDP substrate "
        "and the 1/(U^2 T) dilute coefficient and one-dithiol-per-product "
        "form that l05_txnrd1, l10_rnr_udp and l05_rnr_gdp all use, so this "
        "arm differs from the UDP arm only in substrate and site pool, and "
        "from the glutaredoxin arm of l10_rrm2b only in reductant. "
        "Assumed: that the same coefficient applies to the thioredoxin and "
        "the glutathione branches of this form. No measured partition "
        "between the two reductant systems for human M1M2B is transferred, "
        "so the branch split in any run follows the two cosubstrate amounts "
        "and is not a prediction. Water and protons implicit. One cytidine "
        "stays on its ribose and one dithiol becomes one disulfide, so "
        "neither is counted twice, and the holoenzyme is retained."
    )
    holo: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    dithiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(
        rate=activity * holo * substrate * dithiol,
        per_cycle=[move(1, substrate, product), move(1, dithiol, disulfide)],
        publish_extent=True,
    )


# No new stock, no new turnover. The holoenzyme policy is in l10_rrm2b, CDP's
# in l10_ndpk_cdp and the reduced thioredoxin's is now in its owner l05_txnrd1,
# which had none. dCDP and the disulfide are only formed here.
parts: tuple[Component, ...] = (
    ThioredoxinCoupledReduction(holo=holo, substrate=cdp, product=dcdp, dithiol=reduced,
                                disulfide=oxidized).named("l10_m1m2b_cdp_thioredoxin"),
)
start: dict[Stock, Quantity] = {}
