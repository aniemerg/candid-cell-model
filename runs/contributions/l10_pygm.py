"""Optional muscle extension of the l05_ppp1r3e subunit pair.
Set muscle fraction to one for a PYGM cohort and vary b at matched
AMP. Even after PP1 reversal, AMP can sustain G1P delivery to PGM1.
Use the shared a route for PHKG1 output. No additional enzyme supply:
retain the closed a+b cohort. One Pi and one accessible glucosyl
residue are spent per G1P. Assume rapid nondepleting AMP binding.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l05_ppp1r3e import form_b, g1p
from runs.contributions.l10_glycogen import glycogen
from runs.contributions.l10_nak import phosphate_c


class MusclePhosphorylaseB(Component):
    source = (
        "P11217 RHEA:41732. Mouse muscle extracts PMC2343558 show "
        "AMP-sensitive b activity in the low micromolar range. Assume "
        "50 micromolar midpoint (upper low-AMP comparison, not fitted) "
        "and local 100 micromolar/U accessible AMP. Ignore competing "
        "nucleotides. Borrow a-form rate at saturation. Default zero "
        "muscle fraction preserves the generic low-AMP scenario."
    )
    resting: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    linear: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    muscle = parameter(0, within=(0, 1))
    midpoint = parameter(0.5 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * U * T), nonnegative=True)
    shorten = cycle(
        rate=activity * resting * muscle * signal / (midpoint + signal) * linear * pi,
        per_cycle=[spend(1, linear), spend(1, pi), form(1, product)], publish_extent=True,
    )


route = MusclePhosphorylaseB(resting=form_b, signal=amp, linear=glycogen, pi=phosphate_c,
                             product=g1p)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
