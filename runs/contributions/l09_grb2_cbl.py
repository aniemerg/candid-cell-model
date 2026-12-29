"""R-HSA-183036, PMIDs 10514377 and 15021893. Model a free
GRB2 pulse separate from preassembled GRB2:SOS1. Use one effective
Y1068 per dimer as in l07_egfr_mek2. A single tag package commits
one liganded chain at dimer separation. Return the other unmarked
EGF:EGFR to the monomer pool. Track both ligands and both receptors
in the recruited state and one phosphate in sorted cargo, assuming
the uptake machinery tolerates either Y1068 or Y1045 marking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_egf import pair, bound, atp_c, adp_c
from runs.contributions.l12_spry2 import active, donor, sorted_cargo
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Grb2Relay(Component):
    source = (
        "Borrow GRB2-SOS1 capture 1/(U² T), CBL transfer 1/(U T) "
        "and a 1/T effective phosphatase reset on failed encounters."
    )
    pair: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * pair * adaptor * atp,
                 per_cycle=[move(1, pair, held), spend(1, adaptor), move(1, atp, adp)])
    abort = cycle(rate=off * held, per_cycle=[move(1, held, pair), form(1, adaptor), form(1, pi)])
    tag = cycle(rate=transfer * held * donor,
                per_cycle=[move(1, held, cargo), form(1, other), form(1, adaptor), spend(1, donor)],
                publish_extent=True)


grb2, complexed, held = (cell.stock(cytosol, name, U) for name in (
    "free_grb2", "grb2_c_cbl", "egfr_py1068_grb2_c_cbl"))
parts: tuple[Component, ...] = (
    InhibitorBinding(inhibitor=grb2, partner=active, bound=complexed).named("assemble_grb2_cbl"),
    Access(pool=complexed).named("grb2_cbl_access"),
    Access(pool=held).named("egfr_grb2_cbl_access"),
    Grb2Relay(pair=pair, adaptor=complexed, held=held, atp=atp_c, adp=adp_c, pi=phosphate_c,
              donor=donor, cargo=sorted_cargo, other=bound),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (grb2, complexed, held)}
