"""R-HSA-8849906 and PMID 16495444. SALM1 can associate with the
extracellular NR1 portion or via PSD95. Follow assembled NR1/NR2B
in the KIF17 cohort. Permit either recruitment order to the same
triple state. Do not require a second SALM1 when PSD95 is present.

Compare receptor internalization and SALM2 association at equal
arrival across SALM1 inputs. Count one receptor and SALM1 in each
new state, one DLG4 only in triple. Assume distinct synaptic clusters
exclude other retention routes until release.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_dlg4 import surface, retained, dlg4
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_nefl import ReceptorAnchor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Salm1Cluster(ReceptorAnchor):
    source = (
        "Borrow DLG4 1/(U T) capture and 0.25/T release on all edges "
        "for a noncooperative cycle. Require release before uptake."
    )


site, direct, triple = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("surface_lrfn2", "salm1_nr1_nr2b", "salm1_nr1_nr2b_dlg4")
)
parts: tuple[Component, ...] = (
    Salm1Cluster(receptor=surface, site=site, held=direct).named("salm1_nr1_capture"),
    Salm1Cluster(receptor=retained, site=site, held=triple).named("salm1_nmda_dlg4"),
    Salm1Cluster(receptor=direct, site=dlg4, held=triple).named("dlg4_nmda_salm1"),
    Access(pool=site).named("lrfn2_access"),
    Access(pool=direct).named("lrfn2_direct_access"),
    Access(pool=triple).named("lrfn2_dlg4_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
