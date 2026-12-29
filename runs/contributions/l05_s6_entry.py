"""O00159 P62753. PMID 16877530 reports upstream S6 accumulation
when nuclear myosin I or actin function is limited in HeLa cells.
Follow a closed already imported eS6 cohort to the nucleolus.
Use available nuclear MYO1C from the B-WICH route. Assume nuclear
actin permissive. Do not infer a direct S6-motor complex, a motor
step length or an additional obligatory role during pore export.

At equal nucleoplasmic S6 compare B-WICH partner assembly versus
eS6 loading on the RPS23 route. Arrival retains the motor. Count
S6 in transit, free nucleolar and incorporated, plus free losses.
Keep l05_rps6 rapid arrival off for this cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_rps6 import free
from runs.contributions.l06_norc import myosin
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class NucleolarDelivery(Component):
    source = (
        "Borrow B-WICH rapid nucleotide equilibration. Assume a single "
        "effective ATP turnover per assisted arrival, 1 T at unit inputs. "
        "Buffer water and protons. Actual coupling unknown."
    )
    motor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    speed = parameter(1 / (U * U * T), nonnegative=True)
    deliver = cycle(rate=speed * motor * cargo * atp,
                    per_cycle=[move(1, cargo, delivered), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


cargo = cell.stock(nucleus, "nucleoplasmic_rps6", U)
parts: tuple[Component, ...] = (
    NucleolarDelivery(motor=myosin, cargo=cargo, delivered=free, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {cargo: 0 * U}
