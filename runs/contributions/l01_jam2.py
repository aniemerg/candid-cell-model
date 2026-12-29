"""JAM3-assisted alpha4beta1 adhesion to opposing JAM2.

P57087. PMID 12070135 reports JAM3 dependence of alpha4beta1
recognition of JAM2 on human lymphoid cells. Model a contact patch
with one opposing JAM2 equivalent per JAM3, then recruitment of one
available integrin. This ordered patch approximates facilitation
without inferring a single ternary molecular binding site. Assume
permissive extracellular divalents and retain only talin-supported
integrin contacts.

At equal alpha4beta1 and JAM3 vary opposing JAM2 sites and compare
free talin after attachment. Count both patches toward JAM2 and JAM3.
Only the reinforced patch also holds a talin and an integrin pair.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l02_tenascin import TenascinContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_krit1 import TalinAttachment, filament, talin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PatchFormation(TransContact):
    source = "Assume 1/(U T) association and 2 T mean life for the initial contact."


class PatchReinforcement(TenascinContact):
    source = "Borrow beta1 ligand capture at 1/(U T), 2 T residence and 3/T allocation."


jam2, jam3, patch, receptor, engaged, reinforced = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "opposing_jam2", "surface_jam3", "jam2_jam3_patch", "surface_itga4_itgb1",
        "itga4_itgb1_talin", "jam2_jam3_itga4_itgb1_talin",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=patch).named("jam_patch_access"),
    PatchFormation(receptor=jam3, sites=jam2, occupied=patch),
    TalinAttachment(tracks=filament, tail=receptor, talin=talin,
                    attached=engaged).named("alpha4beta1_talin"),
    PatchReinforcement(site=patch, engaged=engaged, adhesion=reinforced),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
