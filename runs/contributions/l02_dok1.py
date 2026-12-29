"""Q99704. Does the beta3 tail mark redistribute DOK1 and talin?

PMID 18156175 isolated domains show a reversal of binding preference
at phosphorylated beta3 Tyr747. PMID 12359711 supports this mark on
alphaVbeta3. Supply a premarked fraction instead of the same amount
of free heterodimer. Hold modification constant during early contact.
Assume mutual exclusion and allow tenascin engagement of either
talin-bound state. No additional ligand contacts by DOK1 inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l02_tenascin import BetaThreeAttachment, TenascinContact, filament, talin, receptor, site
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TailDocking(ProteoglycanRetention):
    source = (
        "Use only the preference ordering. Assume unit association, "
        "1 T DOK1 residence before and 4 T after marking. Shorten "
        "talin residence from 2 T to 1 T on the marked tail."
    )


free, marked, weak, strong, attached, contact = states = tuple(cell.stock(cytosol, name, U) for name in (
    "accessible_dok1", "surface_itgav_itgb3_py747", "dok1_itgav_itgb3",
    "dok1_itgav_itgb3_py747", "talin1_itgav_itgb3_py747", "tnc_talin1_itgav_itgb3_py747",
))
parts: tuple[Component, ...] = (
    Access(pool=free).named("dok1_access"),
    Access(pool=marked).named("beta3_py747_access"),
    TailDocking(core=free, partner=receptor, bound=weak, off=1 / T).named("dok1_unmarked"),
    TailDocking(core=free, partner=marked, bound=strong, off=0.25 / T).named("dok1_marked"),
    BetaThreeAttachment(tracks=filament, tail=marked, talin=talin, attached=attached,
                        release=1 / T).named("talin_marked_beta3"),
    TenascinContact(site=site, engaged=attached, adhesion=contact).named("tnc_marked_beta3"),
    synthesis(free, 0 * U / T, source="Conditional cytosolic DOK1 input."),
    degradation(free, 0.05 / T, source="Borrow DOK5 free lifetime of 20 T."),
)
# Compare beta1 attachment and both TNC contacts at fixed receptor
# totals. Weak and strong hold one DOK1. Marked, strong, attached
# and contact each retain one phosphate on beta3.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
