"""At matched ERK2 and total ERK1, shift ERK1 toward its active
state and follow unmarked SYN1, bundles and free filament. Count
two activation phosphates per active ERK1, three per marked SYN1.
Use a closed ERK1 pulse with no expression or loss during cycling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_syn1 import syn, marked
from runs.contributions.l10_dusp7 import ERK2Turnover, dusp7, mek1
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ERK1Turnover(ERK2Turnover):
    source = (
        "P27361, Q02750 and Q16829. Assume the same MEK1 and DUSP7 "
        "access and lumped 2 T activation and reset times as ERK2 "
        "at unit inputs. Shared ATP, dilute unsaturated regulators."
    )


class SynapsinMarking(Component):
    source = (
        "P27361 RHEA:17989, PMIDs 8622996 and 8702879 MAP kinase "
        "phosphorylation of SYN1. Assume ERK1 and ERK2 can complete "
        "the same three-site product with equal illustrative unit-input "
        "rates. Omit intermediates as in l01_syn1."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    write = cycle(rate=transfer * enzyme * substrate * atp,
                  per_cycle=[move(1, substrate, product), move(3, atp, adp)], publish_extent=True)


plain = cell.stock(cytosol, "unphosphorylated_erk1", U)
active = cell.stock(cytosol, "doubly_phosphorylated_erk1", U)
parts: tuple[Component, ...] = (
    ERK1Turnover(phosphatase=dusp7, kinase=mek1, inactive=plain, active=active,
                 atp=atp_c, adp=adp_c, pi=phosphate_c),
    SynapsinMarking(enzyme=active, substrate=syn, product=marked, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {plain: 0 * U, active: 0 * U}
