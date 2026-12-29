"""Optional acid-sensitive channel cohort under a fixed inward Na drive.

Q96FT7 GO:0015280 contributes_to IBA 885873. PMID 18662336, CHO-K1
coexpression, reports ASIC4 association with and downregulation of ASIC1a.
Represent withdrawal into a nonconducting cohort as one possible mechanism.
Do not assign proton-activated conductance to isolated ASIC4. Count one
effective ASIC4 site per available ASIC1a channel equivalent, without
specifying pore composition. Assume no replacement over a single pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_mct1 import h_out
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AcidSensitiveEntry(Component):
    source = (
        "Borrow 2/T inactivation from l08_kcnd3. Assume 1 T association "
        "at unit ASIC4 and 1 T activation at 1 U exchangeable external "
        "protons. Treat this as a signal with negligible proton binding. "
        "No mapping to pH. Ignore recovery and voltage changes in this pulse."
    )
    regulator: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    withheld: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    desensitized: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    opening = parameter(2 / T, nonnegative=True)
    closure = parameter(2 / T, nonnegative=True)
    permeability = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    access = share(ready, capacity=limit * ready, grant=proportional)
    withdraw = cycle(
        rate=capture * regulator * ready,
        per_cycle=[spend(1, regulator), spend(1, ready), form(1, withheld)],
    )
    activate = flow(source=ready, target=conducting, rate=opening * ready * signal / (signal + 1 * U))
    desensitize = flow(source=conducting, target=desensitized, rate=closure * conducting)
    entry = flow(source=outer, target=inner, rate=permeability * conducting * outer, publish_total=True)


asic4, ready, withheld, conducting, desensitized = (
    cell.stock(cytosol, name, U) for name in (
        "available_asic4", "ready_asic1a", "asic4_asic1a_withheld",
        "conducting_asic1a", "desensitized_asic1a",
    )
)
gate = AcidSensitiveEntry(regulator=asic4, ready=ready, withheld=withheld, conducting=conducting,
                           desensitized=desensitized, signal=h_out, outer=sodium_out, inner=sodium_in)
parts: tuple[Component, ...] = (gate,)
# Supply ready channels and vary ASIC4. Follow cumulative Na entry and Na/K pump demand.
start: dict[Stock, Quantity] = {
    asic4: 0 * U, ready: 0 * U, withheld: 0 * U, conducting: 0 * U, desensitized: 0 * U,
}
