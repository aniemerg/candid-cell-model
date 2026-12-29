"""MAR02500 RHEA:40148. Follow an optional matrix C20:0 input.
P49753 includes C20 among long-chain ACOT2 substrates. GeneReviews
NBK6816 includes C20 at the upper end of VLCAD activity. Borrow
the C18 HADHA/B route at equal dilute coefficients. This does not
estimate delivery or partition relative to peroxisomal metabolism.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref
from runs.contributions.l03_acot2 import StearateRelease, active, c18
from runs.contributions.l03_long_chain import LongHydroxyTransfer, LongSplit, sites
from runs.contributions.l03_stearoyl import StearoylEntry, vlcad
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class EicosanoateRelease(StearateRelease):
    source = "Assume C18 ACOT2 response for C20 with negligible joint occupancy and buffered water."


c20, acid, enoyl, hydroxy, keto = (
    cell.stock(matrix, name, U) for name in (
        "eicosanoyl_coa", "eicosanoate", "trans_2_eicosenoyl_coa", "hydroxy_c20_coa_3s", "oxo_c20_coa_3",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=c20).named("matrix_eicosanoyl_coa_access"),
    EicosanoateRelease(enzyme=active, ester=c20, acid=acid, free=ref.coa),
    StearoylEntry(active=vlcad, donor=c20, enoyl=enoyl, oxidized=ref.oxidized,
                   radical=ref.radical).named("vlcad_c20"),
    LongHydroxyTransfer(enzyme=sites, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                        nad=ref.nad, nadh=ref.nadh).named("matrix_c20_middle"),
    LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=c18, c2=ref.acetyl_coa).named("hadhb_c20"),
)
# At matched C20 input vary ACOT2. Direct release returns a CoA.
# Shortening consumes one CoA to release C18 and C2 thioesters.
start: dict[Stock, Quantity] = {s: 0 * U for s in (c20, acid, enoyl, hydroxy, keto)}
