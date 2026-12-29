"""R-HSA-3301237. Partition GCN5 between SAGA and ATAC.

PMC4661412 reports roughly sixfold (ATAC) and tenfold (SAGA) gains
in human GCN5 catalytic efficiency versus isolated enzyme on H3
substrate. Borrow their ratio for the effective H3K14 reaction.
K14 is a representative substrate shared with TAF-engaged SAGA,
not an assertion of complex-specific selectivity. Omit KAT14 catalysis.

Represent reassociation of KAT2A with matched TADA2A-containing
partners as a reversible swap. The complementary TADA2B-containing
partners are conserved, without requiring direct subunit displacement.
Only the original SAGA route supplies and retires enzyme equivalents.
At matched donor compare 0 and 0.5 U ATAC partner input for K9ac and
K14ac recruitment. Each transfer consumes one shared acetyl-CoA.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_kmt2b import WradExchange
from runs.contributions.l09_turnover import Access
from runs.contributions.l07_saga import saga, acetyl_coa, coa
from runs.contributions.l07_tftc import K14Transfer, k14_free, k14_ac
from runs.nuclear_inventory import cell, nucleus


class GcnExchange(WradExchange):
    source = "Assume 1/(U T) effective encounter both ways, borrowing WRAD partition kinetics."


class AtacTransfer(K14Transfer):
    source = "PMC4661412. Scale the TAF-engaged GCN5 rate by 6/10, a peptide-to-chromatin estimate."


partners = cell.stock(nucleus, "tada2a_atac_complement", U)
released = cell.stock(nucleus, "tada2b_saga_complement", U)
active = cell.stock(nucleus, "active_kat2a_atac", U)
# The ATAC complement is drawn by this swap and by the PCAF swap of
# l04b_pcaf_atac, so its one policy sits here with the declaration.
parts: tuple[Component, ...] = (
    Access(pool=partners).named("tada2a_atac_complement_access"),
    GcnExchange(original=saga, released=released, catalyst=partners, assembled=active),
    AtacTransfer(enzyme=active, donor=acetyl_coa, acceptor=k14_free, product=k14_ac, coa=coa,
                 activity=0.18 / (U * U * T)),
)
start: dict[Stock, Quantity] = {partners: 0 * U, released: 0 * U, active: 0 * U}
