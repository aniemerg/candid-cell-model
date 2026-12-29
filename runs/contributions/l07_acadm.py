"""P11474. PMC517878 reports direct MCAD promoter activation by
ERRalpha with PGC-1alpha in reporter assays and additional indirect
PPARalpha effects. Select the direct increment only in a permissive
muscle context. Use l03_esrra coactivator state and locus scale.

PMID 7829528 (Saijo and Tanaka 1995, abstract read; rat liver
mitochondria, control and riboflavin-deficient) supports
FAD-dependent mitochondrial folding of the homotetramer: in
riboflavin-deficient mitochondria more imported MCAD stayed in the
high molecular weight HSP60 complex and less reached tetramer, and
chasing with FAD released it from HSP60. FAD loading is therefore no
longer permissive here. A folded chain takes one flavin from the
matrix pool that SLC25A32 fills before it can join a tetramer, as
l03_ivd_fad, l03_gcdh_fad and l03_acads_fad do for their cohorts.
That pool is shared with SDHA flavinylation, ETF, ETFDH, FDXR,
D2HGDH, PRODH2, IVD, GCDH and ACADS, so a riboflavin shortage now
holds back MCAD tetramers and with them medium-chain oxidation,
while the unloaded chains wait rather than assemble. Interpret its active U as tetramers. Compare available
and absent ACADM sites at fixed ERRalpha. Follow PGC-1alpha left
for TFAM and ETF reduction on octanoyl-CoA. Count one locus, one
receptor and one coactivator per bound unit. Count precursor and
matrix chains plus four per active or retired MCAD.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions import translation as tr
from runs.contributions.l03_atp5b_promoter import RespiratoryTarget
from runs.contributions.l03_esrra import receptor, product
from runs.contributions.l03_etfdh import EtfdhFad
from runs.contributions.l03_slc25a32 import inside
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_etf import mcad
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell, nucleus


class AcadmResponse(RespiratoryTarget):
    source = (
        "Borrow ESRRA effective 1/(U² T) coactivation, 1/T reset, "
        "one RNA per occupied unit per T and 1/T precursor arrival. "
        "Polymerase, export and import machinery permissive."
    )


class McadFlavinLoading(EtfdhFad):
    source = (
        "PMID 7829528 for the dependence, no rate. Assumed one T "
        "encounter at unit FAD and unit folded chain, the slope used for "
        "ETFDH, FDXR, IVD, GCDH and ACADS. One flavin retained per "
        "chain, four per tetramer, and it leaves with the enzyme at the "
        "measured loss below. HSP60 holding is not a separate state."
    )


class McadMaturation(Component):
    source = "Assume concerted dilution-limited assembly with one tetramer/T at 1 U flavinylated chains."
    chain: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * U * T), nonnegative=True)
    join = cycle(rate=assembly * chain * chain * chain * chain,
                 per_cycle=[spend(4, chain), form(1, active)], publish_extent=True)


locus = cell.stock(nucleus, "acadm_err_response", U)
bound = cell.stock(nucleus, "acadm_esrra_pgc1a", U)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "acadm_" + key, U) for key in ("mrna", "inactive", "ribosomes", "precursor")
)
chain = cell.stock(matrix, "folded_acadm_chain", U)
loaded = cell.stock(matrix, "flavinylated_acadm_chain", U)
# Measured: non-dividing primary human hepatocyte ACADM half-lives 227.889
# and 268.583 h (Mathieson et al., PMID 29449567, row 45, gene-level).
# Mean on a 10 min per T clock, half-life about 1490 T. This replaces a
# zero loss. The only supply is the conditional ACADM message above, so
# without it the 1 U start of l10_etf declines by about 0.05% per T. The
# constitutive ACADM supply of a resting hepatocyte is unresolved here.
loss = 0.693147 / (248.236 * 6 * T)
parts: tuple[Component, ...] = (
    AcadmResponse(factor=receptor, coactivator=product, locus=locus, bound=bound,
                  message=message, precursor=precursor, imported=chain),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_acadm"),
    tr.MessageDecay(message=message, inactive=inactive).named("acadm_decay"),
    McadFlavinLoading(precursor=chain, flavin=inside, bound=loaded).named("l03_acadm_fad_loading"),
    McadMaturation(chain=loaded, active=mcad),
    # ERRalpha here and PPARA in l04_acadm_ppara draw on one vacant element.
    Access(pool=locus).named("acadm_element_access"),
    pt.degradation(mcad, loss, source="Measured hepatocyte half-life, PMID 29449567 row 45."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (locus, bound, message, inactive, engaged, precursor, chain, loaded)
}
