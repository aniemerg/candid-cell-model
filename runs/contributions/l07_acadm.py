"""P11474. PMC517878 reports direct MCAD promoter activation by
ERRalpha with PGC-1alpha in reporter assays and additional indirect
PPARalpha effects. Select the direct increment only in a permissive
muscle context. Use l03_esrra coactivator state and locus scale.

PMID 7829528 supports FAD-dependent mitochondrial folding and a
homotetramer. Assume rapid presequence removal, Hsp60 assistance
and permissive FAD loading with one flavin per chain implicit as
in l10_etf. Interpret its active U as tetramers. Compare available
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


class McadMaturation(Component):
    source = "Assume concerted dilution-limited assembly with one tetramer/T at 1 U mature chains."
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
    McadMaturation(chain=chain, active=mcad),
    # ERRalpha here and PPARA in l04_acadm_ppara draw on one vacant element.
    Access(pool=locus).named("acadm_element_access"),
    pt.degradation(mcad, loss, source="Measured hepatocyte half-life, PMID 29449567 row 45."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (locus, bound, message, inactive, engaged, precursor, chain)
}
