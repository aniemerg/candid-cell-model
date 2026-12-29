"""PMID 23828042 Supplementary Fig S5A reports increased human
UPF1 mRNA stability when DHX34 is limiting. Model a supplied responsive
UPF1 template fraction as competent for surveillance after translation
termination. Borrow DHX34-assisted recruitment of UPF2 (PMID 25220460)
without specifying an EJC. Assume released termination factors and one
effective ATP per productive remodeling. SMG1 phosphorylation occurs
only downstream on the original docked route.

Compare DHX34 at equal UPF2 and UPF1 template input for cumulative
new reader and SMG1C access. One template per held or docked complex,
one DHX34 per held, one pre-existing UPF1 throughout surveillance.
Release UPF2 immediately as in l09_dhx34. Keep the short-run closed
UPF1 approximation except for translated additions, with no direct
reader supply. Previously initiated chains may finish.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_dhx34 as motor, l04_smg1 as nmd, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Upf1Surveillance(Component):
    source = "Assume encounter at 1/T for unit inputs and 1 T effective remodeling at unit ATP and adaptor."
    message: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(rate=encounter * message * kinase * reader * motor,
                    per_cycle=[move(1, message, held), spend(1, kinase), spend(1, reader), spend(1, motor)])
    abort = cycle(rate=release * held,
                  per_cycle=[move(1, held, message), form(1, kinase), form(1, reader), form(1, motor)])
    handoff = cycle(rate=turnover * held * adaptor * atp,
                    per_cycle=[move(1, held, docked), form(1, motor), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


message, inactive, held, busy = (cell.stock(cytosol, name, U) for name in
                                  ("upf1_message", "upf1_inactive", "dhx34_upf1_self", "upf1_ribosomes"))
parts: tuple[Component, ...] = (
    Access(pool=message).named("upf1_template_access"),
    Access(pool=held).named("upf1_autoregulation_access"),
    tr.MessageDecay(message=message, inactive=inactive).named("upf1_basal_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=nmd.upf1).named("upf1_translation"),
    Upf1Surveillance(message=message, kinase=nmd.active, reader=nmd.upf1, motor=motor.active, held=held,
                     adaptor=motor.upf2, docked=nmd.docked, atp=motor.atp_c, adp=motor.adp_c, pi=motor.phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, held, busy)}
