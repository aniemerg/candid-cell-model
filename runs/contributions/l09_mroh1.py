"""Q8NDA8. PMID 38538795 supports RAB7 recruitment and human
MROH1 self-assembly at constriction sites. Apply to the existing
reforming tubule cohort as a conditional contribution to scission.
Compare STX17 delivery and RAB7-dependent endosome maturation at
fixed spent capacity. No new lysosome slots. Count each assembly
in both RAB7-GTP and MROH1 totals.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, move, parameter, reads_amount, reads_flow, spend
from runs.contributions.l08_mcc import gtp
from runs.contributions.l09_reformation import reform, tubules
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MrohAssembly(Component):
    source = (
        "Count MROH1 in complete assembly equivalents, one accessible "
        "Rab7-GTP per unit. Use 1 T encounter at unit Rab and 1 U "
        "tubule midpoint, then 1 T disassembly. Assume Rab hydrolysis "
        "only after release. Allow a supplemental scission contribution "
        "up to the basal maturation rate, half-maximal at 1 U assemblies. "
        "Reformation still owns the full capacity transfer."
    )
    rab: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    tubules: Stock = reads_amount(U)
    recovery: Flow = reads_flow(U / T)
    docking = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    gain = parameter(1, nonnegative=True)
    recruit = cycle(rate=docking * rab * mobile * tubules / (1 * U + tubules),
                    per_cycle=[move(1, mobile, assembled), spend(1, rab)])
    release = cycle(rate=off * assembled,
                    per_cycle=[move(1, assembled, mobile), form(1, rab)])
    scission = control(target=recovery, replace=recovery.baseline * (1 + gain * assembled / (1 * U + assembled)))


mobile = cell.stock(cytosol, "available_mroh1_units", U)
assembled = cell.stock(cytosol, "rab7a_mroh1_scission_units", U)
parts: tuple[Component, ...] = (
    MrohAssembly(rab=gtp, mobile=mobile, assembled=assembled, tubules=tubules,
                 recovery=reform.return_slots),
    Access(pool=mobile).named("mroh1_access"),
    synthesis(mobile, 0 * U / T, source="Optional extra MROH1 cohort."),
    degradation(mobile, 0.1 / T, source="Borrow AP5 machinery lifetime for free units."),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, assembled: 0 * U}
