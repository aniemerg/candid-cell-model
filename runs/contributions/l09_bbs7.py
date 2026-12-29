"""Q8IWZ6. PMID 22302990 reports nuclear shuttling evidence,
BBS7-RNF2 interaction and increased RNF2 protein upon BBS7 loss.
Use the supported cofactor in place of assigning a new promoter.
Compare BBSome completion and H2AK119ub at fixed folded BBS7
with nuclear entry off and on. The disposal mechanism is tentative.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_bbsome import seven
from runs.contributions.l07_ring2 import ring2
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus


class BbsPartition(Component):
    source = (
        "Assume one free RNF2 per nuclear BBS7 and exclusion from "
        "PRC1 while held. Match BBS2 unit capture and assume 2 T "
        "residence. Set import to 1/T for the shuttling comparison "
        "and retirement to 1/(U T) to test an additional disposal "
        "branch with one package from an unresolved E3. BBS7 has "
        "no assigned catalytic activity."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    entry = parameter(0 / T, nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    retirement = parameter(0 / (U * T), nonnegative=True)
    enter = flow(source=outside, target=inside, rate=entry * outside)
    leave = flow(source=inside, target=outside, rate=exit_rate * inside)
    bind = cycle(rate=binding * inside * reader,
                 per_cycle=[move(1, reader, held), spend(1, inside)])
    detach = cycle(rate=escape * held, per_cycle=[move(1, held, reader), form(1, inside)])
    commit = cycle(rate=retirement * held * donor,
                   per_cycle=[move(1, held, tagged), form(1, inside), spend(1, donor)])


inside, held, tagged, busy, products = (
    cell.stock(nucleus, name, U) for name in (
        "free_bbs7", "bbs7_rnf2", "tagged_rnf2", "proteasome_rnf2", "rnf2_peptide_units",
    )
)
# Held contributes to BBS7 and RNF2. Only free RNF2 sees baseline loss.
route = BbsPartition(outside=seven, inside=inside, reader=ring2, held=held,
                     donor=nuclear_donor, tagged=tagged)
parts: tuple[Component, ...] = (
    route,
    Access(pool=seven).named("folded_bbs7_access"),
    Access(pool=inside).named("nuclear_bbs7_access"),
    Access(pool=held).named("bbs7_rnf2_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_rnf2"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_rnf2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (inside, held, tagged, busy, products)}
