"""Q13242. Human tau reporter work (PMID 15009090) and UniProt
assign SRp30c/SRSF9 a repressive role at exon 10. Assume competing
productive complexes with RBM4, without requiring coincident binding
sites. Transfer direction only. Borrow RBM4 association, dissociation
and SRSF11 response. Use half the unassisted inclusion hazard as an
illustrative contrast to the twofold RBM4 assumption. No absolute
protein count transferred from liver to a neuronal scenario.

Compare 0 and 1 U SRSF9 with matched RBM4 and MAPT for 3R versus
4R output and MARK1 substrate. Count bound as one U1, one SRSF9
and one precursor. Only free protein retires.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_rbm4 as activating
from runs.contributions.l08_srsf11 import engaged, factor, free_u1, three, four
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class RepressedInclusion(activating.ExonTen):
    source = __doc__


free = cell.stock(nucleus, "available_srsf9", U)
bound = cell.stock(nucleus, "mapt_u1_srsf9", U)
parts: tuple[Component, ...] = (
    RepressedInclusion(free=free, substrate=engaged, bound=bound, repressor=factor,
                       u1=free_u1, three=three, four=four, gain=0.5),
    Access(pool=bound).named("mapt_u1_srsf9_access"),
    Access(pool=free).named("srsf9_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear SRSF9 pulse only."),
    degradation(free, 0.05 / T, source="Borrow free RBM4 20 T lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
