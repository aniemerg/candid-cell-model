"""Independent teaching example for R03-A-005-CPX-2320.

Complex Portal CPX-2320 and CPX-2329 (R03-C-019-CPX-2329) both list
A6NHQ4(0), O75530(0), Q15022(0) and Q16576(0). Treat these as one
effective shared set. The free and specific ports respectively represent
Q92800(0) and Q9Y483(0) for CPX-2320, Q15910(0) and Q5T6S3(0) for CPX-2329.

The (0) markers leave multiplicities unresolved. Both rosters are inferred
(ECO:0005547). The common supply, reversible 1:1:1 accounting, rate laws
and numbers are hypothetical. The rosters give no assembly mechanism.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, function, parameter, reads_amount, spend,
)


@function(units_of="free")
def available_pairs(free: Quantity, specific: Quantity) -> Quantity:
    """Count possible pairs without creating a stock or reserving material."""
    return free if free.value <= specific.value else specific


class VariantAssembly(Component):
    """Supply assembled catalyst to the chromatin component.

    With equal free and specific amounts, both change in lockstep.
    For one variant, shared then plays the partner role in runs.ezh1.
    """

    source = "CPX-2320 and CPX-2329 rosters. Illustrative assembly and release."
    free: Stock = reads_amount(U)
    shared: Stock = reads_amount(U)
    specific: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)

    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)

    assemble = cycle(
        rate=association * available_pairs.of(free, specific) * shared,
        per_cycle=[spend(1, free), spend(1, shared), spend(1, specific), form(1, assembled)],
        publish_extent=True,
    )
    release = cycle(
        rate=dissociation * assembled,
        per_cycle=[spend(1, assembled), form(1, free), form(1, shared), form(1, specific)],
        publish_extent=True,
    )
