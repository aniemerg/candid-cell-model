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

PMID 27773687 supports PRPF38A scaffolding MFAP1 and Snu23
(ZMAT2). Assume one preassembled unit per resolved B particle,
released at activation. Compare reduced prepared trimer with
matching free partners but limiting MFAP1 for Brr2 occupancy and
WBP4 demand. Include held in all three scaffold partner totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_u46 as b
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class MajorB(Component):
    source = "Split the 0.5 T unit-input unwinding into two assumed equal delays."
    available: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    u4: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(4 / (U * U * T), nonnegative=True)
    opening = parameter(4 / (U * T), nonnegative=True)
    assemble = cycle(rate=binding * available * partners * helicase * trimer / (1 * U),
                     per_cycle=[move(1, available, held), spend(1, partners), spend(1, helicase), spend(1, trimer)])
    unwind = cycle(rate=opening * held * atp,
                   per_cycle=[move(1, held, activated), form(1, u4), form(1, partners),
                              form(1, helicase), form(1, trimer), move(1, atp, adp), form(1, pi)], publish_extent=True)


prpf38a, mfap1, zmat2, pair, trimer = (cell.stock(nucleus, name, U) for name in (
    "free_prpf38a", "free_mfap1", "free_zmat2", "prpf38a_mfap1", "prpf38a_mfap1_zmat2",
))
partners = cell.stock(nucleus, "rbm42_snrnp27_sets", U)
held = cell.stock(nucleus, "major_b_brr2_rbm42_snrnp27", U)
parts: tuple[Component, ...] = (
    Access(pool=b.helicase).named("major_b_helicase_access"),
    MajorB(trimer=trimer, available=b.pre_b, partners=partners, helicase=b.helicase, held=held,
           activated=b.activated, u4=b.u4, atp=b.atp_c, adp=b.adp_c, pi=b.phosphate_c),
)
start: dict[Stock, Quantity] = {partners: 0 * U, held: 0 * U}
# Keep the reference unit trimer stable. Only optional free inputs
# follow this assumed MFAP1-first order and 1 T unit encounters.
class Prp38Completion(Component):
    source = "Assume stable ZMAT2 incorporation after reversible MFAP1 capture, 2 T pair residence."
    pair: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=capture * pair * third,
                 per_cycle=[move(1, pair, assembled), spend(1, third)], publish_extent=True)


parts += (
    CapPartner(cap=prpf38a, partner=mfap1, occupied=pair, association=1 / (U * T)).named("prpf38a_mfap1"),
    Access(pool=pair).named("prpf38a_mfap1_access"),
    Prp38Completion(pair=pair, third=zmat2, assembled=trimer),
)
start.update({prpf38a: 0 * U, mfap1: 0 * U, zmat2: 0 * U, pair: 0 * U, trimer: 1 * U})
