"""Coat droplet triacylglycerol with PPARA-induced PLIN2.

R-HSA-1989770. PMID 19710929 (primary human and mouse hepatocytes,
Wy14643) names ADFP, the earlier symbol for PLIN2, among known
PPARalpha targets induced in both species. Borrow direction only,
with no fold change. Select free NCOA1 as the one coactivator and
pool the other listed cofactors as permissive.

PMID 17872589: ADRP expressed in HEK 293 cells targeted lipid
droplets, lowered the rate of triacylglycerol hydrolysis by 50% and
reduced ATGL association with droplets. Represent this as new PLIN2
moving accessible triacylglycerol into the covered cohort of
l09_plin2, where PNPLA2 does not reach it. Keep that module's one
covered equivalent per coat unit and complete local masking. The
measured 50% is a cell average and is not used to set the per-site
effect. Coating is taken as lasting until the existing HSPA8 and
LAMP2A route extracts PLIN2 and exposes the lipid again.

Covered cohort was previously supplied only as a pulse, so palmitate
release, ACSL1 activation and chaperone-mediated uncoating now respond
to PPARA. Free PLIN2 is assumed short-lived. Compare a PPARA pulse at
fixed triacylglycerol and PNPLA2. Count each lipid equivalent once as
accessible or covered. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l04_apoa5_ppara import ppara_message
from runs.contributions.l05_pnpla2 import tag
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l09_plin2 import covered
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class DropletCoating(Component):
    source = (
        "PMID 17872589. Assume 1/(U T) capture of accessible lipid by free "
        "PLIN2 and no spontaneous release. The owner of the lipid pool "
        "shares it, so this step adds no policy."
    )
    protein: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    coat = cycle(rate=association * protein * lipid,
                 per_cycle=[move(1, lipid, coated), spend(1, protein)], publish_extent=True)


plin2 = cell.stock(cytosol, "free_plin2", U)
engaged = cell.stock(cytosol, "plin2_ribosomes", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, message = ppara_message("plin2", ncoa1)
parts += (
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=plin2).named("l04_translate_plin2"),
    # Translation is the only source. Loss of the unbound protein is assumed fast.
    degradation(plin2, 0.5 / T, source="Assume 2 T lifetime for PLIN2 not bound to a droplet."),
    Access(pool=plin2).named("l04_free_plin2_access"),
    DropletCoating(protein=plin2, lipid=tag, coated=covered).named("l04_plin2_coating"),
)
start.update({plin2: 0 * U, engaged: 0 * U})
