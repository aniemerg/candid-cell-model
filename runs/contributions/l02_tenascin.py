"""Immobilized tenascin-C can retain talin through endothelial alphaVbeta3.

R-HSA-2681667, PMID 7693733 implicates both alphaVbeta3 and alpha2beta1
in attachment to human tenascin. Isolate the former in a short pulse
of stable, assembled integrins. PMID 17218263 supports beta3 tail
binding to talin. Count extracellular sites rather than whole TNC
oligomers. Assume talin engagement precedes persistent matrix contact,
and matrix release precedes talin release, as for laminin-111.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l12_krit1 import TalinAttachment, filament, talin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaThreeAttachment(TalinAttachment):
    source = (
        "PMID 17218263. Borrow actin dependence, 1/T association at unit "
        "inputs and 2 T residence from beta1, without ICAP1 competition."
    )


class TenascinContact(Component):
    source = (
        "Use l12_laminin111 synthetic rates and allocation to isolate "
        "depletion of talin. Mechanical signaling remains unresolved."
    )
    site: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    adhesion: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    loss = parameter(0.5 / T, nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    access = share(engaged, capacity=limit * engaged, grant=proportional)
    bind = cycle(rate=association * site * engaged,
                 per_cycle=[move(1, engaged, adhesion), spend(1, site)])
    release = cycle(rate=loss * adhesion,
                    per_cycle=[move(1, adhesion, engaged), form(1, site)])


receptor = cell.stock(cytosol, "surface_itgav_itgb3", U)
engaged = cell.stock(cytosol, "itgav_itgb3_talin1", U)
site = cell.stock(cytosol, "matrix_tenascin_c_site", U)
adhesion = cell.stock(cytosol, "tnc_itgav_itgb3_talin1", U)
attachment = BetaThreeAttachment(tracks=filament, tail=receptor, talin=talin, attached=engaged)
contact = TenascinContact(site=site, engaged=engaged, adhesion=adhesion)
parts: tuple[Component, ...] = (attachment, contact)
# Compare beta1 talin occupancy with and without TNC sites at fixed
# beta3, beta1, talin and polymer input. Count both beta3 complexes
# toward total talin and receptor, and only adhesion toward matrix sites.
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, engaged, site, adhesion)}
