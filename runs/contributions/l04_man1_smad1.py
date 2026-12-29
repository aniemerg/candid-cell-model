"""doi:10.1038/s41467-025-58681-x. Human HeLa BMP-4 data report
combined SMAD1/5/8 dephosphorylation dependent on MAN1, CTDNEP1
and NEP1R1. Apply this direction to the existing SMAD1 branch. Assume
transient opening of a CBP-free nuclear trimer permits reset of one
SMAD1, with immediate dissociation and cytosolic return of all three
proteins. The second SMAD1 remains phosphorylated. No inference about
isoform-specific rates.

Compare MAN1 availability at fixed BMP input for CBP engagement and
lipin activation. Recover one unmodified SMAD1, one doubly marked
SMAD1, one SMAD4 and two phosphate equivalents per event. Keep the
phosphatase assembled, as for SMAD2. Buffer water and transport.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_lemd3 as envelope, l07_smad as signal
from runs.contributions.l03_acvr2a import smad1


class Smad1EnvelopeReset(Component):
    source = "Borrow SMAD2 reset hazard 0.5/T at unit assembled phosphatase per eligible trimer."
    enzyme: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    reset: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * enzyme * trimer,
                      per_cycle=[spend(1, trimer), form(1, reset), form(1, marked),
                                 form(1, partner), form(2, phosphate)], publish_extent=True)


parts: tuple[Component, ...] = (
    Smad1EnvelopeReset(enzyme=envelope.bound, trimer=signal.heterotrimer, reset=smad1,
                       marked=signal.smad1_p, partner=signal.smad4, phosphate=envelope.er.phosphate_c),
)
start: dict[Stock, Quantity] = {}
