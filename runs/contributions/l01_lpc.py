"""Connect LRAT's 2-acyl product to the shared 1-acyl LPC inventory.

R03 O95237 85161 (RHEA:17469). l11_rbp1 already performs acyl transfer
from ER phosphatidylcholine to retinol. Only the residual acyl group
changes position here. Follow GPC release through PNPLA6 and PC recovery
through MBOAT2 at fixed total LPC, varying the retinol pulse.
"""
from cellmodel import Component, Quantity, Stock, T, flow, parameter, reads_amount, U
from runs.contributions.l11_rbp1 import lpc as sn2
from runs.contributions.l12_pnpla6 import lpc as sn1


class LpcMigration(Component):
    source = (
        "Pluckthun and Dennis, Biochemistry 1982 21:1743-1750, 31P NMR "
        "on palmitoyl LPC isomers: about 90% 1-acyl at equilibrium. "
        "Borrow the 9:1 ratio for spontaneous migration in a mixed ER "
        "pool. Assume fixed pH and a 2 T relaxation time. Fatty acid "
        "composition and membrane effects on rates remain unresolved."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    forward = parameter(0.45 / T, nonnegative=True)
    reverse = parameter(0.05 / T, nonnegative=True)
    migrate = flow(source=second, target=first, rate=forward * second, publish_total=True)
    return_acyl = flow(source=first, target=second, rate=reverse * first, publish_total=True)


migration = LpcMigration(first=sn1, second=sn2)
# l06_scd5 allocates the 1-acyl pool among competing consumers.
parts: tuple[Component, ...] = (migration,)
start: dict[Stock, Quantity] = {}
