"""Recover MARK1-released 4R tau via mobile calcineurin beta.

OPM-P16298-P10636, PMID 12064514 (PC12 and SH-SY5Y) supports
calcineurin-sensitive 12E8 signal. PMID 21985311 supports MARK1
phosphorylation of repeat sites. Interpret the single l07_mark1 mark as
one accessible repeat phosphoserine, leaving Ser262 vs Ser356 unresolved.
Transfer family activity to PPP3CB in the existing mobile PPP3R1-CaM
holoenzyme, assuming access to soluble neuronal tau after AKAP5 release.

With fixed MARK1 and free tracks compare MAP7D2 capture with and
without released enzyme. Count free plus lattice plus phosphorylated tau
against translation input. Each mark removed releases one phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_akap5 import mobile
from runs.contributions.l07_mark1 import marked, tau
from runs.contributions.l10_nak import phosphate_c


class TauRecovery(Component):
    source = (
        "PMID 12064514. Borrow AKAP5 NFAT reporter rate at low substrate "
        "occupancy. Assume buffered water and negligible competition. "
        "Use the same finite activated cohort and calcium reset."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reset = cycle(rate=activity * enzyme * substrate,
                  per_cycle=[move(1, substrate, free), form(1, pi)], publish_extent=True)


parts: tuple[Component, ...] = (
    TauRecovery(enzyme=mobile, substrate=marked, free=tau, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {}
