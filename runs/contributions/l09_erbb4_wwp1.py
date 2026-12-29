"""R-HSA-1253300 (Reactome release 99). WW domains of WWP1 (Q9H0M0)
and ITCH (Q96J02) dock on PY motifs in the ERBB4 (Q15303) tail,
without ligand or receptor phosphorylation. PMID 19047365 (breast
cancer lines, co-immunoprecipitation with motif mutants) ranks PY2
above PY3 above PY1 for WWP1 and finds the CYT-1 tail the better
partner. PMID 17463226 reports the ITCH contact. Neither gives a
rate or an affinity in cells, so every coefficient here is assumed.

Dock the existing unliganded surface receptor of l12_nrg3, read as
a CYT-1-like chain, on the WWP1 of l09_wwp1 and the ITCH of
l09_arrdc1. One ligase per chain, the two mutually exclusive.
Liganded and marked receptor, m80 and s80 are left out, a limit of
scope and no claim of protection. A docked chain is withheld from
new neuregulin contact while it dwells, an accounting choice the
sources neither support nor exclude. Docking is reversible and
tags nothing. The docked stocks are the substrate handed to
R-HSA-1253282, whose owner imports them from here.

Compare NRG1 and NRG3 marking, RUNX2 tagging and NUMB-NOTCH1 sorting
at fixed receptor and varied ligase. Count each ligase in free and
docked stocks beside its other clients, and ERBB4 in free, both
docked, engaged and marked stocks. ITCH is absent until its
l09_arrdc1 pulse is supplied, so that arm is silent by default.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_arrdc1 import itch
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_wwp1 import active as wwp1
from runs.contributions.l12_nrg3 import receptor
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Erbb4TailDocking(InhibitorBinding):
    source = (
        "Assumed. Single WW to PY contacts are weak, so set association "
        "0.1/(U T), tenfold below the unit contact used for other WWP1 "
        "and ITCH clients, and keep their 2 T residence (0.5/T). At "
        "1 U receptor and 0.25 U free WWP1 about 5% of chains dock. "
        "Avidity across three PY motifs and CYT-2 are unresolved."
    )


wwp1_docked = cell.stock(cytosol, "wwp1_surface_erbb4", U)
itch_docked = cell.stock(cytosol, "itch_surface_erbb4", U)
parts: tuple[Component, ...] = (
    Erbb4TailDocking(inhibitor=wwp1, partner=receptor, bound=wwp1_docked,
                     association=0.1 / (U * T)).named("l09_erbb4_wwp1_docking"),
    Erbb4TailDocking(inhibitor=itch, partner=receptor, bound=itch_docked,
                     association=0.1 / (U * T)).named("l09_erbb4_itch_docking"),
    # One policy per docked stock, published by its owner for the tagging step to share.
    Access(pool=wwp1_docked).named("l09_erbb4_wwp1_docked_access"),
    Access(pool=itch_docked).named("l09_erbb4_itch_docked_access"),
)
start: dict[Stock, Quantity] = {wwp1_docked: 0 * U, itch_docked: 0 * U}
