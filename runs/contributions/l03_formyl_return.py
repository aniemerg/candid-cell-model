"""Human-GEM MAR04505, EC 3.5.4.9. Reverse l02_mthfd2l ring
opening. MTHFD1L formate capture can now feed methenyl reduction
as well as MTFMT. Keep H+ and water buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_mthfd2l import active, formyl, methenyl


class FolateRingClosure(Component):
    source = (
        "Biochemistry 1983 22:1005-1013, 85:15 formyl:methenyl "
        "solution ratio in maleate buffer. Borrow the ratio against "
        "the existing 1/(U T) opening coefficient as an illustrative "
        "fixed-pH approximation. Matrix pH and folate tails may differ."
    )
    enzyme: Stock = reads_amount(U)
    open_form: Stock = reads_amount(U)
    closed_form: Stock = reads_amount(U)
    activity = parameter((15 / 85) / (U * T), nonnegative=True)
    close_ring = flow(source=open_form, target=closed_form,
                      rate=activity * enzyme * open_form, publish_total=True)


# One C1 and one folate carrier conserved regardless of ring state.
parts: tuple[Component, ...] = (
    FolateRingClosure(enzyme=active, open_form=formyl, closed_form=methenyl),
)
start: dict[Stock, Quantity] = {}
