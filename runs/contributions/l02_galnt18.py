"""A weak GalNAc transferase can share some reporters but not others.

Q6P9A2 RHEA:23956. PMID 22186971 Table I at 500 micromolar reports
P7 and hT1B product in pmol per nominal hour at equivalent enzyme
input: 23 and 428 (T1), 11 and 34 (T16), 12 and 12 (T18). The text
notes extended detection times for T18. Use these values as relative
weights only. Neither reporter is assigned to a native protein target.
Model one available O site per reporter, assumed core 1 compatible.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_galnt1 import donor, galnt1, initiated
from runs.contributions.l02_galnt16 import active as galnt16
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.protein_turnover import degradation, synthesis


class ReporterChoice(Component):
    source = (
        "Borrow T1 1/T unit scale for hT1B. Weight dilute demands by "
        "Table I relative to that condition. Include donor and reporter "
        "competition with 2/T site ceiling. Use separate reporter pulses "
        "to avoid inferring multi-acceptor affinities. Buffer Mn and H+."
    )
    one: Stock = reads_amount(U)
    sixteen: Stock = reads_amount(U)
    eighteen: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    initiated: Stock = reads_amount(U)
    first = parameter(1 / (U * U * T), nonnegative=True)
    second = parameter((34 / 428) / (U * U * T), nonnegative=True)
    weak = parameter((12 / 428) / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(bare, capacity=limit * bare, grant=proportional)
    _inputs = bare * donor
    t1 = cycle(rate=first * one * _inputs,
               per_cycle=[move(1, bare, initiated), move(1, donor, udp)], publish_extent=True)
    t16 = cycle(rate=second * sixteen * _inputs,
                per_cycle=[move(1, bare, initiated), move(1, donor, udp)], publish_extent=True)
    t18 = cycle(rate=weak * eighteen * _inputs,
                per_cycle=[move(1, bare, initiated), move(1, donor, udp)], publish_extent=True)



active = golgi_stock("active_galnt18")
ht1b = golgi_stock("ht1b_reporter_site")
p7 = golgi_stock("p7_reporter_site")
common = dict(one=galnt1, sixteen=galnt16, eighteen=active, donor=donor, udp=udp, initiated=initiated)
parts: tuple[Component, ...] = (
    ReporterChoice(bare=ht1b, **common).named("ht1b_choice"),
    ReporterChoice(bare=p7, first=(23 / 428) / (U * U * T),
                   second=(11 / 428) / (U * U * T), **common).named("p7_choice"),
    synthesis(active, 0.05 * U / T, source="Assume balanced Golgi delivery at 1 U."),
    degradation(active, 0.05 / T, source="Borrow free T1 illustrative 20 T lifetime."),
)
# Compare C1GALT1 demand varying T18 at equal P7 versus hT1B input.
# The three extents sum to lost sites, UDP released and added GalNAc.
start: dict[Stock, Quantity] = {active: 1 * U, ht1b: 0 * U, p7: 0 * U}
