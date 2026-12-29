"""O43615. Can matrix-face motor assembly limit TIMM23 slot addition?

PMIDs 30598479 and 24636990 motivate a TIMM17B-containing cohort
with DNAJC19 and MAGMAS. Represent successive filling of effective
partner sets, not an obligatory insertion sequence. One of each
per unit is an assumption. Resolve TIMM44 recruitment at the matrix
face before providing partners for inserted TIMM23. HSPA9 remains
exchangeable in l03_p5cs. Other accessory factors are permissive.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l03_timm23_import import PamCompletion, partners
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PamPair(ProteoglycanRetention):
    source = "Match TIMM23 completion unit association. Assume 2 T residence before commitment."


pam16, pam18, pair, scaffold, ready, free = states = tuple(cell.stock(matrix, name, U) for name in (
    "available_magmas", "inserted_dnajc19", "magmas_dnajc19",
    "available_timm17b_timm50_sets", "pam_lacking_timm44_timm23", "available_timm44",
))
# PMID 29449567 Data 2 row 4880 primary hepatocyte half-lives
# 118.705 and 111.475 h. Apply mean to free TIMM44 as a proxy with
# 10 min/T from l03_slc25a13. Total copies do not determine free U.
loss = 0.693147 / (115.09 * 6)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("magmas_pair_access"),
    Access(pool=free).named("timm44_access"),
    PamPair(core=pam16, partner=pam18, bound=pair, off=0.5 / T).named("magmas_engage"),
    PamCompletion(subunit=pair, partners=scaffold, channel=ready).named("pam_j_module"),
    PamCompletion(subunit=free, partners=ready, channel=partners).named("pam_timm44"),
    synthesis(free, 0 * U / T, source="Optional matrix TIMM44 delivery."),
    degradation(free, loss / T, source="Free lifetime proxy above."),
)
# Replace supplied partners with equal constituent inputs. Vary
# TIMM44 and compare P5CS import with fixed inserted TIMM23. Include
# partners, new slots and cargo-loaded slots once in each input total.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
