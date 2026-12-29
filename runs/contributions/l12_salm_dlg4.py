"""Reactome R-HSA-8849891, PMID 16495444 and NCBI Gene 78999.
Resolve one PSD95 per surface SALM in the neuronal cohort. SALM3
can sequester scaffold without assuming it also binds NR2B. At fixed
DLG4 compare receptor uptake and SALM2 AMPAR capture across SALM3
inputs. Count one DLG4 and one corresponding SALM in each pair and
add one GluN1/GluN2B receptor in the existing triple stocks.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_dlg4 import surface, dlg4
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_nefl import ReceptorAnchor
from runs.contributions.l12_salm1 import site as one, triple
from runs.contributions.l12_salm2 import free as two, nmda
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScaffoldContact(ReceptorAnchor):
    source = (
        "Assume independent contacts. Borrow receptor capture 1/(U T) "
        "and release 0.25/T for PSD95 and SALM1 or SALM3. Match SALM2 "
        "release 0.5/T in l12_salm2 for either assembly order."
    )


three, first, second, third = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("surface_lrfn4", "salm1_dlg4", "salm2_dlg4", "salm3_dlg4")
)
parts: tuple[Component, ...] = (
    ScaffoldContact(receptor=dlg4, site=one, held=first).named("salm1_scaffold"),
    ScaffoldContact(receptor=dlg4, site=two, held=second, off=0.5 / T).named("salm2_scaffold"),
    ScaffoldContact(receptor=dlg4, site=three, held=third).named("salm3_scaffold"),
    ScaffoldContact(receptor=surface, site=first, held=triple).named("salm1_pair_capture"),
    ScaffoldContact(receptor=surface, site=second, held=nmda).named("salm2_pair_capture"),
    Access(pool=first).named("salm1_pair_access"),
    Access(pool=second).named("salm2_pair_access"),
    Access(pool=nmda).named("salm2_nmda_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
