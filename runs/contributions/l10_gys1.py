"""Phosphorylated GYS1 retains glucose 6-P dependent extension.

doi:10.1038/s41594-022-00799-3 reports activation constants 0.33-1.8 mM
for insect-cell-expressed phosphorylated human GYS1. Take an illustrative
1 mM within that range, or 10 U on the PGM1 scale of 100 micromolar/U.
Pool inhibited phosphoforms and approximate rapid noncooperative activation.
No phosphatase turnover or glucose 6-P consumption accompanies rescue.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_glycan import udp
from runs.contributions.l10_agl import g6p
from runs.contributions.l10_ampk import inhibited
from runs.contributions.l10_glycogen import glycogen, udp_glucose


class AllostericExtension(Component):
    source = (
        "P13807 RHEA:18549. Borrow preprimed ends and maximal dilute "
        "donor activity from GlycogenExtension. Count one UDP released "
        "per residue transferred by either enzyme form. Buffer protons."
    )
    marked: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    residues: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    half = parameter(10 * U, within=(0.001, 1000))
    activity = parameter(0.5 / (U * T), nonnegative=True)
    extend = cycle(
        rate=activity * marked * donor * activator / (half + activator),
        per_cycle=[spend(1, donor), form(1, residues), form(1, released)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    AllostericExtension(marked=inhibited, activator=g6p, donor=udp_glucose,
                        residues=glycogen, released=udp),
)
start: dict[Stock, Quantity] = {}
