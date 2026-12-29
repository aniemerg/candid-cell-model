"""doi:10.1038/s41467-025-58681-x. Human cell evidence supports
MAN1 scaffolding CTDNEP1–NEP1R1 and SMAD2 at the inner nuclear membrane.
Assume reversible recruitment from the continuous ER envelope, reducing
free phosphatase for lipin activation. Follow a mobile MAN1 cohort only.
Vary accessible MAN1 with matched receptor and lipin input. Count bound
phosphatase with ER supply and free loss. Each reset returns two phosphate
equivalents plus one SMAD2 and one SMAD4, leaving the scaffold intact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l10_ctdnep1 as er, l10_tgfbr1 as signal
from runs.contributions.l07_rbpms import imported
from runs.contributions.l06_pak1ip1 import Mdm2Retention
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class EnvelopeRecruitment(Mdm2Retention):
    source = "Assume one MAN1 per phosphatase pair, 1/(U T) capture and 2 T residence."


class EnvelopeReset(Component):
    source = (
        "Borrow SCP2 effective 0.5/(U T) reset. Pool transient opening "
        "of the nuclear pair, both hydrolyses and rapid export. Buffer water."
    )
    enzyme: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    reset: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * enzyme * pair,
                      per_cycle=[move(1, pair, reset), form(1, partner), form(2, phosphate)],
                      publish_extent=True)


man1 = cell.stock(nucleus, "accessible_lemd3", U)
bound = cell.stock(nucleus, "man1_ctdnep1_nep1r1", U)
parts: tuple[Component, ...] = (
    Access(pool=er.active).named("ctdnep1_envelope_access"),
    EnvelopeRecruitment(available=er.active, partner=man1, retained=bound),
    EnvelopeReset(enzyme=bound, pair=imported, reset=signal.smad2,
                  partner=signal.smad4, phosphate=er.phosphate_c),
)
start: dict[Stock, Quantity] = {man1: 0 * U, bound: 0 * U}
