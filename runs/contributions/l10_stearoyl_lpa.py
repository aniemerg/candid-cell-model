"""Human-GEM MAR00499, RHEA:37196. Compete with SCD for stearoyl-CoA.

At equal glycerol-3-P, compare C18:0 retention in LPA to incorporation
into the mixed ER lipin substrate when AGPAT4 is present. The second
transfer also consumes FADS1 output, shared with the C16 branches.
Each completed PA accounts for two acyl chains and two CoA releases.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_fads1 import acyl
from runs.contributions.l01_gpcpd1 import glycerol3p
from runs.contributions.l01_naa80 import coa
from runs.contributions.l06_scd5 import stearoyl
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ctdnep1 import pa
from runs.contributions.l10_palmitoleoyl import lpa as monoene
from runs.contributions.l11_agpat4 import PolyunsaturatedAcylation, active
from runs.contributions.l11_gpat4 import GlycerolAcylation, enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StearoylEntry(GlycerolAcylation):
    source = (
        "Q86UL3. Select the C18:0 donor of MAR00499. Borrow the "
        "microsomal GPAT4 dilute approximation from l11_gpat4, "
        "1/(U² T), assuming equal access for both C18 donors."
    )


class SecondChain(PolyunsaturatedAcylation):
    source = (
        "Q9NRZ5, RHEA:19709. Retain arachidonoyl-CoA selection of "
        "l11_agpat4. Assume sn-1 C18:0 and C16:1 are accepted like "
        "C16:0 with the same illustrative 1/(U² T) coefficient."
    )


lpa = cell.stock(cytosol, "er_1_stearoyl_lpa", U)
parts: tuple[Component, ...] = (
    StearoylEntry(active=enzyme, donor=stearoyl, acceptor=glycerol3p, product=lpa, released=coa).named("stearoyl_lpa_stearoylentry"),
    SecondChain(active=active, donor=acyl, acceptor=lpa, product=pa, released=coa).named("agpat4_180"),
    SecondChain(active=active, donor=acyl, acceptor=monoene, product=pa, released=coa).named("agpat4_161"),
    # The 20:4 branch here and the DHA branch in l10_agpat4_dha both spend it.
    Access(pool=lpa).named("er_1_stearoyl_lpa_access"),
)
start: dict[Stock, Quantity] = {lpa: 0 * U}
