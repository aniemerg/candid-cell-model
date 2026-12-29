"""GalNAc-T14 competes before the first addition on MUC5AC.

Q96FL9 PMID 12507512 and PMID 22186971 Table I support overlapping
human T14, T1 and T16 mucin reporter activity. Use an optional T14
pulse given tissue variation. One site opportunity per bare molecule,
without equating the preferred positions of the three enzymes.
Restrict access to the existing bare reporter, leaving primed
glycopeptide recognition to its separately evidenced routes.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l01_galnt1 import OGalNAcInitiation, donor, galnt1, initiated
from runs.contributions.l02_galnt16 import peptide
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.protein_turnover import degradation, synthesis


class BareReporterAccess(Component):
    source = (
        "Allow three unit initiation demands per T. Use T1 dilute "
        "reporter scale for T14 as a neutral comparison. No transfer "
        "of kidney transcript enrichment to active protein amount."
    )
    available: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)


active = golgi_stock("active_galnt14")
shared = dict(donor=donor, bare=peptide, initiated=initiated, udp=udp)
route = OGalNAcInitiation(active=active, **shared).named("t14_muc5ac")
parallel = OGalNAcInitiation(active=galnt1, **shared).named("t1_muc5ac")
parts: tuple[Component, ...] = (
    BareReporterAccess(available=peptide), route, parallel,
    synthesis(active, 0 * U / T, source="Optional pulse of mature Golgi T14."),
    degradation(active, 0.05 / T, source="Borrow T1 illustrative 20 T lifetime."),
)
# Compare T16 access to the bare and primed reporters with and without
# T14. Loss of bare molecules equals T14 + T1 + T16 bare extents,
# each contributing one site to C1GALT1 or alternative extension.
start: dict[Stock, Quantity] = {active: 0 * U}
