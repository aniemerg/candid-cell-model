"""Competing Golgi peptide and glycopeptide sites supply C1GALT1.

Q8N428 RHEA:23956. Use primary Table II (PMC3336867, PMID 22186971)
column headings. Muc5AC and Muc5AC-3 have GalNAc-T16 Km 344 and
299 micromolar. The supplied 251 and 310 values are Vmax in pmol/h
in this table. Borrow only their ratio at matched enzyme input.
Track one newly available acceptor on each of two independent reporters.
The existing glycan on the primed reporter is outside the count.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_galnt1 import donor, initiated
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.protein_turnover import degradation, synthesis


class MucinInitiation(Component):
    source = (
        "Assume competing acceptors at 0.3 mM/U, linear UDP-GalNAc "
        "dependence and buffered Mn. Normalize saturated peptide demand "
        "to 1/T at unit donor. Assume both added sites accessible to "
        "core 1 extension and ignore subsequent additions by GALNT16."
    )
    enzyme: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    plain_half = parameter((344 / 300) * U, within=(0.001, 1000))
    primed_half = parameter((299 / 300) * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    relative = parameter(310 / 251, nonnegative=True)
    _demand = activity * enzyme * donor / (1 + peptide / plain_half + primed / primed_half)
    initiate = cycle(rate=_demand * peptide / plain_half,
                     per_cycle=[move(1, peptide, product), move(1, donor, released)], publish_extent=True)
    add_site = cycle(rate=_demand * relative * primed / primed_half,
                     per_cycle=[move(1, primed, product), move(1, donor, released)], publish_extent=True)


active = golgi_stock("active_galnt16")
peptide = golgi_stock("muc5ac_reporter_site")
primed = golgi_stock("muc5ac_primed_reporter_site")
route = MucinInitiation(enzyme=active, peptide=peptide, primed=primed, donor=donor, released=udp,
                        product=initiated).named("galnt16_mucininitiation")
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume steady unit delivery to Golgi."),
    degradation(active, 0.05 / T, source="Borrow GALNT1 20 T residence."),
)
# Compare C1GALT1 extent at fixed total reporter and varying primed
# fraction. Each new site and one UDP correspond to one consumed donor.
start: dict[Stock, Quantity] = {active: 1 * U, peptide: 0 * U, primed: 0 * U}
