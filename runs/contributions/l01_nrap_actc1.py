"""Alpha-actinin recruitment to transient cardiac N-RAP sites.

Q86VF7. PMID 19233165 follows N-RAP and actin before alpha-actinin
organization in living cardiomyocytes. Use an ACTC1-containing
developing cardiac cohort with accessible ACTN2 dimers. Treat
one already incorporated ADP-actin as a tracer for a nascent
segment. No new actin polymerization, ATP use or skeletal ACTA1
incorporation here.

At matched mature ACTC1 vary KLHL41 recruitment. Compare ACTN2
available for titin and actin available to troponin decoration.
Both states hold one N-RAP and one ADP-actin. Only the later
state retains one alpha-actinin dimer. Require release before
subsequent exchange on this short assembly interval.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_actc1 import mature
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_klhl41 import client
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_actn2 import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NascentFibril(TransContact):
    source = (
        "Borrow ACTA1 N-RAP capture 1/(U T) and 2 T dwell for both "
        "steps. Assume occupied N-RAP inaccessible for ubiquitination."
    )


early = cell.stock(cytosol, "nrap_actc1_adp", U)
late = cell.stock(cytosol, "nrap_actc1_adp_actn2_dimer", U)
parts: tuple[Component, ...] = (
    Access(pool=early).named("nrap_actc1_access"),
    NascentFibril(receptor=client, sites=mature, occupied=early).named("nrap_actc1"),
    NascentFibril(receptor=early, sites=dimer, occupied=late).named("nrap_actn2"),
)
start: dict[Stock, Quantity] = {early: 0 * U, late: 0 * U}
