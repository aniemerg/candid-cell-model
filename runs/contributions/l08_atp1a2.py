"""P50993 RHEA:18353. Optional glial alpha2 beta2 cohort.
PMC4841311, apparent K and Na midpoints 3–5 and 7–8 mM across
heterologous studies, including rat pumps in oocytes (PMC4302754).
Borrow 4 and 7.5 mM. Map monovalent ions to 2 mM/U locally, hence
2 and 3.75 U. Treat ATP separately. Assume fixed potential.

With a glutamate pulse, EAAT2 brings in three sodium and releases
one potassium. One pump cycle restores three sodium but takes two
potassium. Track both ion totals and compare shared ATP and external
glutamate. No FXYD6 gain assigned to this distinct surface heterodimer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l10_nak as ions
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AstrocytePump(Component):
    source = (
        "Independent effective saturation and linear ATP dependence. "
        "Match the unmodulated alpha1 reference of 0.1 U/T at 3 U "
        "internal Na, 2 U external K, 1 U ATP and 1 U assembled pump. "
        "Buffer Mg, protons and water."
    )
    pump: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.45 / (U * T), nonnegative=True)
    k_half = parameter(2 * U, within=(0.001, 1000))
    na_half = parameter(3.75 * U, within=(0.001, 1000))
    transport = cycle(
        rate=activity * pump * atp * ni / (na_half + ni) * ko / (k_half + ko),
        per_cycle=[move(3, ni, no), move(2, ko, ki), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_atp1a2_atp1b2", U)
route = AstrocytePump(pump=active, ni=ions.sodium_in, no=ions.sodium_out,
                      ki=ions.potassium_in, ko=ions.potassium_out,
                      atp=atp_c, adp=adp_c, pi=ions.phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional glial heterodimers."),
    degradation(active, 0.1 / T, source="Borrow alpha1 surface lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
