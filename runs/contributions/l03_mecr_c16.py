"""Human-GEM MAR02028, RHEA:36144 and PMID 12654921.

R-HSA-8952873 describes C6-C16 CoA activity for MECR dimers.
C16 access to matrix MECR in competition with trifunctional protein
is uncertain. Retain zero access until explicitly varied. The 88900
total copies per primary hepatocyte (PMID 35579278 EV2 Tab3 row
8661) do not measure active dimers. Reuse l06_mecr turnover.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_bbox1 import acyl_m
from runs.contributions.l03_mecr_c6 import CoaEnoylReduction, mecr, nadph, nadp
from runs.contributions.l03_slc25a20 import enoyl
from runs.contributions.l09_turnover import Access


class PalmitoylReturn(CoaEnoylReduction):
    source = (
        "Borrow the dilute C6 ceiling and vary fraction separately for "
        "C16. Buffer H+ and retain one CoA on the chain."
    )


route = PalmitoylReturn(enzyme=mecr, substrate=enoyl, saturated=acyl_m, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (
    route, Access(pool=enoyl).named("matrix_trans_c16_access"),
)
# Compare fraction 0 and 0.1 at fixed CPT2 supply. Each return diverts
# C16 from HADHA and can close a VLCAD loop, consuming one NADPH to
# produce two ETF semiquinones without net carbon shortening.
start: dict[Stock, Quantity] = {}
