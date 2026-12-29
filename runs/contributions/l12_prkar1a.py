"""P51817, P10644. PMID 10026146, recombinant PRKX binds
RI-alpha (Kd 10 nM) with inhibition reversed by cAMP (Ka 40 nM).
Resolve mobile cytoplasmic RI-alpha in a renal pulse, separate from
the buffered basal gates and PRRC1-associated background. Assume
homogeneous catalytic pairs and one inhibitory contact per chain.

At fixed total regulatory dimers substitute alpha for beta and
compare polycystin-1 marking and PKIG capture across PRKACA inputs.
Each occupied state holds one dimer and one or two catalytic chains.
Open holds four cAMP until unloading. No conversion of nM to U or
of liver totals and half-lives to renal dimer availability.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_prkx_ri import PrkxCapture, active, camp
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_prkar1b import RIbeta, active as catalytic
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaCapture(PrkxCapture):
    source = (
        "Transfer the RI-beta 1/(U T) per-site capture, 0.5/T "
        "incomplete escape and concerted 1 T opening at unit cAMP. "
        "Assume no free PRKX turnover while bound."
    )


class AlphaCompetition(RIbeta):
    source = (
        "Match RI-beta sequential PRKACA recruitment at 1/(U T), "
        "1 T unit opening and 2 T nucleotide residence. Recycle "
        "the same saturated dimer after either catalytic pair."
    )


dimer, one, two, half, full, saturated = states = tuple(
    cell.stock(cytosol, "prkar1a_dimer_" + name, U)
    for name in ("free", "one_prkx", "two_prkx", "one_c", "two_c", "four_camp")
)
parts: tuple[Component, ...] = (
    AlphaCapture(free=dimer, kinase=active, one=one, two=two, signal=camp, open_dimer=saturated),
    AlphaCompetition(dimer=dimer, kinase=catalytic, half=half, full=full, signal=camp, saturated=saturated),
    Access(pool=dimer).named("prkar1a_free_access"),
    Access(pool=one).named("prkar1a_one_prkx_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
