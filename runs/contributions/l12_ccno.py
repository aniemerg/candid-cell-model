"""R-HSA-9961983 supports positive regulation of CCNO by MCIDAS
with E2F4/5-DP1. Use effective promoter occupancy only. PMC4406653,
mouse tracheal multiciliated cells, reports fewer and larger deuterosomes
without Ccno. Transfer the count direction to the early human assembly
window. Do not infer a direct CCNO-DEUP1 interaction or CDK identity.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l12_mcidas as edm4, l07_edm5 as edm5, transcription as tx, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class SiteFormation(Component):
    source = (
        "Assume CCNO permits faster conversion of translated DEUP1 "
        "into growth capacity. Allow an extra 1/T at saturating cyclin "
        "with 0.1 U midpoint. No change in eventual sites per DEUP1 "
        "if time is unlimited. Borrow l07_ccdc78 promoter weight and "
        "translation timing. Treat cyclin localization as rapid."
    )
    cyclin: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    rate_constant = parameter(1 / T, nonnegative=True)
    organize = flow(source=precursor, target=ready,
                    rate=rate_constant * precursor * cyclin / (0.1 * U + cyclin), publish_total=True)


site = cell.stock(nucleus, "ccno_promoter", U)
message, inactive, engaged, cyclin = (
    cell.stock(cytosol, name, U) for name in (
        "ccno_mrna", "inactive_ccno_mrna", "ccno_ribosomes", "available_cyclin_o",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=site).named("ccno_site_access"),
    Access(pool=edm4.product).named("deup1_organization_access"),
    tr.MessageDecay(message=message, inactive=inactive).named("ccno_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cyclin).named("translate_ccno"),
    degradation(cyclin, 0.05 / T, source="Borrow 20 T CCDC78 free lifetime."),
    SiteFormation(cyclin=cyclin, precursor=edm4.product, ready=edm4.sites),
)
start: dict[Stock, Quantity] = {
    site: 0.001 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U, cyclin: 0 * U,
}
for label, factor in (("ccno_edm4", edm4.assembled), ("ccno_edm5", edm5.assembled)):
    occupied = cell.stock(nucleus, label, U)
    start[occupied] = 0 * U
    parts += (
        edm4.DeupBinding(free=factor, vacant=site, bound=occupied, opened=ac.opened,
                         closed=ac.closed).named(label + "_bind"),
        edm4.DeupOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                        available=occupied, message=message).named(label + "_output"),
    )
# Compare early CCDC78 capture at equal MCIDAS. Both promoter states
# retain their own activator and both site routes consume DEUP1 once.
