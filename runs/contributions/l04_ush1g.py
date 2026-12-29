"""NAR 49:5845 (2021), human SANS localization and loss of function.
Resolve Cajal body residence for freshly assembled U4/U6.U5. Count
one particle in each RNA total. SANS promotes transfer to speckles.
Assume residual transfer without SANS and no obligatory rebinding
after an aborted encounter. At matched SART3 compare retained tri-
particles and PRP28 use at low and unit SANS. No ATP cost assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l04_u46 import retained, tri
from runs.nuclear_inventory import cell, nucleus


class ParticleTransfer(Component):
    source = (
        "Assume basal 5 T residence and 1 T at unit SANS, on the "
        "adjacent PRP4K time scale. SANS acts as a retained cofactor."
    )
    factor: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    basal = parameter(0.2 / T, nonnegative=True)
    facilitated = parameter(0.8 / (U * T), nonnegative=True)
    release = flow(source=assembled, target=mobile,
                   rate=(basal + facilitated * factor) * assembled, publish_total=True)


sans = cell.stock(nucleus, "available_ush1g", U)
parts: tuple[Component, ...] = (ParticleTransfer(factor=sans, assembled=retained, mobile=tri),)
start: dict[Stock, Quantity] = {sans: 1 * U}
