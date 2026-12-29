"""CPX-26435 and doi:10.1038/s41422-018-0094-7. Represent
a supplied B-stage allotment of one RBM42 and one SNRNP27.
The committed particle already accounts for U4, U5 and U6.
Reserve one competent Brr2 unit on a matched B particle, with
U2 recognition handled upstream. Track the activation-competent
state rather than the timing of initial protein association.
Recycling refers to availability of the active allotment. Assume
other constituents permissive. No second debit for PRP4K or DDX23.

At matched WBP4 and ATP vary the B-stage allotment for free Brr2,
WBP4 capture and U4 return. Count held once in all three particle
balances, the Brr2 balance and the factor allotment. Each occupied
exit bypasses the lumped unwinding reaction and retains the same
downstream U5/U6 return. One ATP per successful unwinding.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_u46 as b
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class MajorB(Component):
    source = "Split the 0.5 T unit-input unwinding into two assumed equal delays."
    available: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    u4: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(4 / (U * U * T), nonnegative=True)
    opening = parameter(4 / (U * T), nonnegative=True)
    assemble = cycle(rate=binding * available * partners * helicase,
                     per_cycle=[move(1, available, held), spend(1, partners), spend(1, helicase)])
    unwind = cycle(rate=opening * held * atp,
                   per_cycle=[move(1, held, activated), form(1, u4), form(1, partners),
                              form(1, helicase), move(1, atp, adp), form(1, pi)], publish_extent=True)


partners = cell.stock(nucleus, "rbm42_snrnp27_sets", U)
held = cell.stock(nucleus, "major_b_brr2_rbm42_snrnp27", U)
parts: tuple[Component, ...] = (
    Access(pool=b.helicase).named("major_b_helicase_access"),
    MajorB(available=b.pre_b, partners=partners, helicase=b.helicase, held=held,
           activated=b.activated, u4=b.u4, atp=b.atp_c, adp=b.adp_c, pi=b.phosphate_c),
)
start: dict[Stock, Quantity] = {partners: 0 * U, held: 0 * U}
