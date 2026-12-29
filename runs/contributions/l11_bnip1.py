"""Compare supplemental ER BNIP1 pulses with and without matching
STX18 and USE1. Track p24 delivery and SEC22B reset. Count one BNIP1
in each free, occupied, ready, docked, inbound, cis and 20S state.
ER coat equivalents partition between free, occupied and 20S.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_er_nsf import coat, ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ERPartnerChoice(Component):
    source = (
        "Q12981 PMID 15272311 BNIP1 interaction with alpha-SNAP "
        "and participation in ER syntaxin 18 complex, 293T lysates. "
        "PMID 18834646 for SNARE composition. Represent a free BNIP1 "
        "contact as transient occupation of one local NAPA coat unit. "
        "Hypothesize exclusion of assembly until release. Lump addition "
        "of both other ER Q partners, no obligatory order. Borrow NRZ "
        "one T pairing at unit inputs and assume similar residence. "
        "Supplemental resident cohorts only, no turnover during pulse. "
        "Retain rapid local reassembly of existing NSF reset products."
    )
    qb: Stock = reads_amount(U)
    qa: Stock = reads_amount(U)
    qc: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    recruitment = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=on * qb * adaptor, per_cycle=[move(1, qb, occupied), spend(1, adaptor)])
    release = cycle(rate=off * occupied, per_cycle=[move(1, occupied, qb), form(1, adaptor)])
    assemble = cycle(rate=recruitment * qa * qb * qc,
                     per_cycle=[move(1, qb, assembled), spend(1, qa), spend(1, qc)],
                     publish_extent=True)


bnip1, stx18, use1, occupied = (
    cell.stock(cytosol, name, U) for name in (
        "er_free_bnip1", "er_free_stx18", "er_free_use1_p31", "er_bnip1_napa",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=coat).named("er_napa_access"),
    Access(pool=bnip1).named("er_bnip1_access"),
    ERPartnerChoice(qb=bnip1, qa=stx18, qc=use1, adaptor=coat, occupied=occupied, assembled=ready),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (bnip1, stx18, use1, occupied)}
