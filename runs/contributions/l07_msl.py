"""Assemble active KAT8 on the shared MSL1–MSL2 pair.

R-HSA-3321883 and PMID 16227571 support human MSL with KAT8, MSL1,
MSL2 and MSL3 and chromatin H4K16 preference. Assume one each,
with KAT8 and MSL3 supplied in matched functional sets. No claim of
a stable binary complex. Keep H2B tagging per assembled MSL2 at the
original rate as a null assumption (l09_msl2). K16 writing enters
the single combined donor request in l07_h4, independent of KAT5.

Compare 0 and 0.5 U partner sets at matched MSL1–MSL2. Follow K16
deacetylation by SIRT1 and remaining H4 donor for K12. Count intact
complex in both partner totals. Each K16 transfer spends one donor
and releases one CoA. Only unassembled sets undergo generic loss.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l07_h4 import assembled_msl
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions import l09_msl2 as pair
from runs.nuclear_inventory import cell, nucleus


class MslAssembly(NucleosomeContact):
    source = "PMID 16227571. Borrow 1/(U T) association and 2 T residence from nuclear readers."


partners = cell.stock(nucleus, "matched_kat8_msl3", U)
start: dict[Stock, Quantity] = {partners: 0 * U}
parts: tuple[Component, ...] = (
    MslAssembly(reader=partners, free=pair.msl, bound=assembled_msl),
    RemodelerAccess(pool=pair.msl).named("msl_pair_access"),
    RemodelerAccess(pool=partners).named("msl_partners_access"),
    RemodelerAccess(pool=pair.methyl).named("msl_k79_access"),
    pair.Tagging(ligase=assembled_msl, donor=pair.nuclear_donor, client=pair.empty,
                 tagged=pair.tagged).named("intact_msl_k34"),
    pair.Tagging(ligase=assembled_msl, donor=pair.nuclear_donor, client=pair.methyl,
                 tagged=pair.both).named("intact_msl_k34_after_k79"),
    pt.synthesis(partners, 0 * U / T, source="Optional KAT8 and MSL3 cohort."),
    pt.degradation(partners, 0.05 / T, source="Match MSL1–MSL2 lifetime of 20 T."),
)
