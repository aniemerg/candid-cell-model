"""Which already primed O-glycan cohort receives another GalNAc?

Q86SR1. PMC2517002 human soluble T10 on MUC5AC-3 and MUC5AC-13
glycopeptides identifies Thr2 and Thr12, respectively. Apparent Km
96 and 530 micromolar and turnover 19.8 and 24.0/min. Both add one
GalNAc immediately upstream of an existing one. Track only the next
addition. For the shared -3 reporter, competition with T16 is for
the reporter molecule, without requiring identical site preference.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l01_galnt1 import donor, initiated
from runs.contributions.l02_galnt16 import MucinInitiation, primed
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.protein_turnover import degradation, synthesis


class AdjacentTransfer(MucinInitiation):
    source = (
        "Apply the T16 model at 300 micromolar per U. Here peptide "
        "and primed denote -3 and -13, both primed. Keep relative "
        "turnover, normalizing -3 to 1/T at unit donor. Exclude "
        "uncoupled donor hydrolysis reported in vitro. Buffer Mn. "
        "Use -13 as an isolated comparator for T10 alone."
    )


class PrimedReporterAccess(Component):
    source = "Allow simultaneous unit T16 and T10 demands for the -3 cohort."
    available: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)


active = golgi_stock("active_galnt10")
distal = golgi_stock("muc5ac_13_reporter_site")
route = AdjacentTransfer(enzyme=active, peptide=primed, primed=distal,
                         donor=donor, released=udp, product=initiated,
                         plain_half=(96 / 300) * U, primed_half=(530 / 300) * U,
                         relative=24 / 19.8)
parts: tuple[Component, ...] = (
    PrimedReporterAccess(available=primed), route,
    synthesis(active, 0.05 * U / T, source="Assume balanced unit Golgi availability."),
    degradation(active, 0.05 / T, source="Borrow T16 illustrative 20 T lifetime."),
)
# At fixed primed -3 input compare T16 addition with varying T10.
# Only new sites count toward downstream extension and UDP released.
# In the T10-only comparison vary the fraction primed at position 13.
start: dict[Stock, Quantity] = {active: 1 * U, distal: 0 * U}
