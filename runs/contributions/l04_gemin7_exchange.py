"""PMID 12065586 Sm interactions and PMC2682908 U1 assembly
in cell extracts. Represent the proposed exchange on a supplied
U1 five-Sm cohort still retaining Gemin6/7. No claim that all
subcores contain these proteins. Replace the same amount of
l06_snrpb.first. One SmD3-B closes the ring as one Gemin6/7
pair becomes available to Gemin8-SMN. Compare dimer input at
matched held U1 and incomplete SMN for U2 competition and new
SMN assembly. Count held once in Gemin6, Gemin7 and RNA totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_gemin6 as gem, l06_snrpb as ring
from runs.contributions.l04_strap import strap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SubcoreExchange(Component):
    source = (
        "PMID 15848170 links UNRIP to Gemin6/7. Borrow 1 T closure "
        "from SmRingClosure, including subsequent nuclear entry."
    )
    # PMC2682908 suggests UNRIP assists exchange. Use closure-ready
    # SmD3-B including l04_sm_d3b methylosome output. Assign no
    # methyl transfer to STRAP. Assume 1 T recruitment at 0.25 U
    # STRAP and 2 T residence. Reservation reduces available STRAP
    # for SMN retention. One STRAP in each assisted subcore.
    helper: Stock = reads_amount(U)
    assisted: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    association = parameter(4 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=association * held * helper,
                    per_cycle=[move(1, held, assisted), spend(1, helper)])
    detach = cycle(rate=release * assisted,
                   per_cycle=[move(1, assisted, held), form(1, helper)])
    complete = cycle(rate=capture * dimer * assisted,
                     per_cycle=[move(1, assisted, particle), form(1, helper), spend(1, dimer), form(1, released)],
                     publish_extent=True)


assisted = cell.stock(cytosol, "strap_gemin67_u1_subcore", U)
held = cell.stock(cytosol, "u1_subcore_gemin6_gemin7", U)
parts: tuple[Component, ...] = (
    gem.Access(pool=assisted).named("strap_gemin67_access"),
    SubcoreExchange(helper=strap, assisted=assisted, held=held, dimer=ring.dimer, particle=ring.free_u1, released=gem.pair),
)
start: dict[Stock, Quantity] = {held: 0 * U, assisted: 0 * U}


# PMID 15939020. Human Gemin6/7 binds Sm proteins. Assume one
# pair can engage the existing SmF-containing five-Sm subcore as
# an alternative to direct B/D3 closure. Keep SmF within that RNA
# throughout. Borrow Gemin6/7 1 T capture at 0.25 U and 2 T residence.
# Vary pair availability for STRAP occupancy and direct closure.
parts += (
    gem.Access(pool=ring.first).named("u1_five_sm_access"),
    gem.Access(pool=held).named("u1_gemin67_access"),
    gem.CapPartner(cap=ring.first, partner=gem.pair, occupied=held,
                   association=4 / (U * T)).named("u1_subcore_gemin67"),
)
