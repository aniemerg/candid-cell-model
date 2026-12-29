"""Retinyl esters leave an intestinal cell only with expanded apoB48 particles.

At matched LRAT ester compare retained ester and exported chylomicron
ester with apoA-IV expansion present or absent and with SAR1B varied.
One ester allotment rides with each secreted expanded particle at
saturation. Cell ester plus the exported tracer is conserved by this
route. Implemented without execution. No behavior has been exercised.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, move, parameter, reads_amount
from runs.contributions import l11_sar1b as exit_route
from runs.contributions.l11_apoa4 import golgi as expanded_golgi
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rbp1 import ester
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChylomicronRetinylExport(Component):
    source = (
        "R-HSA-2187332 chylomicrons carrying retinyl esters leave the "
        "enterocyte, APOB as B48 with APOA4. PMID 11181758 (measured, "
        "differentiated Caco-2): retinyl ester secretion occurs only "
        "with chylomicrons, follows chylomicron rather than total apoB "
        "secretion, is not shifted to smaller lipoproteins by Pluronic "
        "L81 and is independent of cellular ester level, with esters "
        "proposed to join during final assembly. PMID 17644776 "
        "(measured, Caco-2): esters appear in chylomicrons, and free "
        "retinol leaves by a separate nonlipoprotein route. Tie ester "
        "export to the l11_apoa4 expanded particle secretion flux by "
        "reading its Golgi cohort and the shared l11_sar1b dispatch "
        "parameter, without consuming particles. Lump core loading "
        "with dispatch. Assume one ester allotment per expanded "
        "particle at saturation and a low 0.1 U ester midpoint, so "
        "export follows particle flux unless ester is nearly "
        "exhausted. The single ester pool does not separate newly made "
        "from stored ester. Unexpanded apoB48 particles carry none. "
        "Remnant uptake of the exported ester is not coupled. "
        "Hepatocyte APOB 3.3e5 copies/cell (PMID 35579278 EV2 Tab3 row "
        "3100) does not describe intestinal apoB48, so no amount is "
        "set from it."
    )
    particles: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    payload = parameter(1, nonnegative=True)
    midpoint = parameter(0.1 * U, within=(0.001, 1000))
    carry = cycle(rate=payload * exit_route.delivery.dispatch * particles * ester / (midpoint + ester),
                  per_cycle=[move(1, ester, exported)], publish_extent=True)


# Extracellular tracer indexed under cytosol, as the l11_apoa4 exported tracer is.
exported = cell.stock(cytosol, "exported_chylomicron_retinyl_ester", U)
# The exported tracer is now drawn twice: LDLR uptake in
# l08b_ldlr_remnant_retinyl and the proteoglycan capture in
# l08b_hspg_remnant_retinyl. Its one policy belongs here.
parts: tuple[Component, ...] = (
    ChylomicronRetinylExport(particles=expanded_golgi, ester=ester,
                             exported=exported).named("l11_cm_retinyl_ester_export"),
    Access(pool=exported).named("exported_chylomicron_retinyl_ester_access"),
)
start: dict[Stock, Quantity] = {exported: 0 * U}
