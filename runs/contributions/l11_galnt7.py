"""Q86SF2 RHEA:23956. PMID 30685086 GalNAc-T7 structures and
PMID 10544240 support consecutive glycosylation of primed cargo.
Assume the shared MUC5AC-3 reporter has one compatible neighboring
site. Do not assign the T10 kinetic constants or infer which site
wins. Use the GALNT1 dilute 1/T scale at unit enzyme and donor
for the remaining bare hydroxyl. Buffer Mn and protons.

Compare T10 and T16 extents at fixed primed input with varying T7.
Count only one next site per reporter, entering the common C1GALT1
and B3GNT6 acceptor pool. One UDP is released per new site. The
original priming glycan is excluded as for T16.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_galnt1 import OGalNAcInitiation, donor, initiated
from runs.contributions.l02_galnt16 import primed
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.protein_turnover import degradation, synthesis


active = golgi_stock("active_galnt7")
route = OGalNAcInitiation(active=active, donor=donor, bare=primed,
                          initiated=initiated, udp=udp).named("galnt7_adjacent_transfer")
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional matched Golgi enzyme pulse."),
    degradation(active, 0.05 / T, source="Borrow GALNT16 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
