"""P54707 RHEA:22044. Human nongastric ATP12A with gastric beta
ATP4B as in the heterologous functional complex of PMID 11341842.
Use one alpha and one beta per mature apical unit. Isolate H/K exchange
without assigning a simultaneous Na flux or assuming tissue prevalence.

Compare MCT1 exchange and Na/K pump demand at equal bath potassium
with and without ATP12A. Per ATP one K enters and one exchangeable H
leaves. In the stated RHEA convention a second external H arises from
hydrolysis, so total tracked proton equivalents increase by the extent.
These buffered equivalents do not predict pH or membrane current.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_mct1 import h_in, h_out
from runs.contributions.l10_nak import potassium_in, potassium_out, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApicalPotassiumPump(Component):
    source = (
        "Use independent synthetic half-response amounts of 1 U ATP, "
        "1 U exchangeable proton and 2 U external K. Choose 0.8/T "
        "turnover to match unmodulated Na/K pump 0.1 U/T at unit "
        "enzyme and half occupancy. Forward drive, Mg and water buffered."
    )
    sites: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    maximum = parameter(0.8 / T, nonnegative=True)
    _ions = hi / (1 * U + hi) * ko / (2 * U + ko)
    exchange = cycle(rate=maximum * sites * _ions * atp / (1 * U + atp),
                     per_cycle=[move(1, ko, ki), spend(1, hi), form(2, ho),
                                move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "apical_atp12a_atp4b", U)
route = ApicalPotassiumPump(sites=active, hi=h_in, ho=h_out, ki=potassium_in, ko=potassium_out,
                            atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional mature apical heterodimer cohort."),
    degradation(active, 0.1 / T, source="Borrow surface Na/K pump 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
