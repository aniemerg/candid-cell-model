"""How does incomplete iduronate sulfation change repeat outcomes?

Q8IZP7 RHEA:56604. PMID 10644753 mouse HS6ST3 accepted N-sulfated
glucosamine beside either uronate. Transfer this permissive specificity
to the optional human isozyme in a Golgi overlap window. PMC4036349
supports exclusion of flanking 6-O sulfate by HS2ST1. Model an escaped
IdoA-GlcNS cohort reaching HS6ST3 before 2-O transfer. Retain this as
a separate endpoint from sites that completed both modifications.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_gal3st1 import Sulfation, pap, paps
from runs.contributions.l02_hs6st2 import product as double
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l05_hs2st1 import heparan, modified_hs
from runs.protein_turnover import degradation, synthesis


class EarlyIduronateAccess(Component):
    source = "Allow HS2ST1 and HS6ST3 simultaneous unit demand as for l02_hs3st4."
    available: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)


class IsozymeThreeTransfer(Sulfation):
    source = (
        "Borrow HS6ST2 1/T reference hazard after 2-O transfer. Set "
        "one quarter as much exposure before that step to represent "
        "partial overlap of normally successive windows. Ignore donor "
        "inhibition and buffer protons. No affinity ranking inferred."
    )


active = golgi_stock("active_hs6st3")
single = golgi_stock("idoa_glcns6s")
early = IsozymeThreeTransfer(active=active, donor=paps, spent=pap, acceptor=heparan,
                             product=single, activity=0.25 / (U * U * T)).named("hs6st3_early")
late = IsozymeThreeTransfer(active=active, donor=paps, spent=pap, acceptor=modified_hs,
                            product=double).named("hs6st3_late")
parts: tuple[Component, ...] = (
    EarlyIduronateAccess(available=heparan), early, late,
    synthesis(active, 0 * U / T, source="Express only for a selected Golgi pulse."),
    degradation(active, 0.05 / T, source="Borrow HS6ST2 20 T residence."),
)
# At fixed iduronate and PAPS vary HS6ST3 and compare HS2ST1 extent
# and later HS3ST4 access. Single contains one added sulfate, double
# contains two even when two alternative enzymes supply its last step.
start: dict[Stock, Quantity] = {active: 0 * U, single: 0 * U}
