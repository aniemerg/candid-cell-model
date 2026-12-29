"""Human-GEM 2.2.0 MAR03353 (CC BY 4.0), P09110.
At matched oleoyl input, compare mature ACAA1 availability
and cis-3 C12 supply to ECI2. Follow 5Z to 3Z, retaining one
bond and releasing one acetyl, peroxide and NADH. Borrow
the upstream dilute C16 coefficients for the remaining turn.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_eci2_c12 import cis
from runs.contributions.l06_px_n9 import c14, turn

parts: tuple[Component, ...]
parts, intermediates = turn("14_n9", c14, cis)
start: dict[Stock, Quantity] = {s: 0 * U for s in intermediates}
