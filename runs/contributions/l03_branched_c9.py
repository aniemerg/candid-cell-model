"""Human-GEM MAR03527-34. Continue the mitochondrial AMACR
(2S) product. Select LCAD and HADHA/B through the C9 passage
and MCAD, ECHS1, HADH and ACAA2 for the shorter C6 branch.
The alpha methyl group makes the first thiolysis release C3.
After the next C2 release, isobutyryl-CoA joins ACAD8.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref
from runs.contributions.l03_acad8 import isobutyryl
from runs.contributions.l03_branched_c11 import s
from runs.contributions.l03_long_chain import LongHydroxyTransfer, LongSplit, sites, lcad, LcadEntry
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_propionyl import propionyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class PropionylRelease(LongSplit):
    source = (
        "MAR03530. Use the same dilute cleavage coefficient. "
        "Here c8 is branched C9, c6 retains the distal methyl "
        "and c2 is the departing propionyl ester."
    )


c6 = cell.stock(matrix, "4_methylpentanoyl_coa", U)
e9, h9, k9, e6, h6, k6 = (
    cell.stock(matrix, f"{state}_{chain}_coa", U)
    for chain in ("2s_6_dimethylheptanoyl", "4_methylpentanoyl")
    for state in ("trans_2", "hydroxy_3s", "oxo_3")
)
# Borrow long and short straight-chain estimates with distal
# branching effects unresolved. Two free CoA and two NAD+ are
# used for the C9 to C3 + C2 + C4 passage. FAD stays bound.
parts: tuple[Component, ...] = (
    Access(pool=s).named("branched_c9_s_access"),
    LcadEntry(active=lcad, donor=s, enoyl=e9, oxidized=ref.oxidized,
              radical=ref.radical).named("lcad_branched_c9"),
    LongHydroxyTransfer(enzyme=sites, enoyl=e9, hydroxy=h9, keto=k9,
                        nad=ref.nad, nadh=ref.nadh).named("hadha_branched_c9"),
    PropionylRelease(enzyme=sites, c8=k9, free=ref.coa, c6=c6, c2=propionyl),
    ref.C6Entry(active=ref.mcad, donor=c6, enoyl=e6, oxidized=ref.oxidized,
                radical=ref.radical).named("mcad_branched_c6"),
    ref.MediumChainOxidation(hydratase=ref.echs1, enzyme=ref.hadh, enoyl=e6,
                             hydroxy=h6, keto=k6, oxidized=ref.nad, reduced=ref.nadh).named("branched_c6_middle"),
    ref.C6Thiolysis(enzyme=ref.acaa2, c8=k6, free=ref.coa, c6=isobutyryl,
                    c2=ref.acetyl_coa).named("acaa2_branched_c6"),
)
start: dict[Stock, Quantity] = {p: 0 * U for p in (e9, h9, k9, c6, e6, h6, k6)}
