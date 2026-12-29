"""R-HSA-901047, PMID 16940051. Compare P-domain recruitment
after Glc1Man9 recognition on returned UGGT2 clients. Choose a
disulfide-containing cohort. Allow ERp57 departure without processing
or one effective intrachain isomerization with client release.
No net change in disulfide number. Both branches feed the same
glucosidase and MANEA substrates. Include one lectin, client, glucose
and PDIA3 in each ternary state. Compare free CANX for CDH1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l02_calr as crt, l02_erqc_return as cnx
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LectinIsomerization(Component):
    source = (
        "PMC122301 isolated CRT P-domain binding, approximate Kd 9 µM. "
        "Assume 10 µM/U local availability and 1/(U T) encounter, "
        "borrow same affinity for CANX pending full-complex estimates. "
        "Assume 1 T productive residence with rapid lectin release."
    )
    lectin: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.9 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=association * client * enzyme,
                    per_cycle=[move(1, client, ternary), spend(1, enzyme)])
    dissociate = cycle(rate=escape * ternary,
                       per_cycle=[move(1, ternary, client), form(1, enzyme)])
    complete = cycle(rate=turnover * ternary,
                     per_cycle=[move(1, ternary, released), form(1, enzyme), form(1, lectin)],
                     publish_extent=True)


active = cell.stock(cytosol, "er_available_pdia3", U)
parts: tuple[Component, ...] = (
    Access(pool=active).named("erp57_lectin_access"),
    synthesis(active, 0.05 * U / T, source="Balance 1 U free ERp57 availability."),
    degradation(active, 0.05 / T, source="Borrow free CALR 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
for name, lectin, client in (("calr", crt.free, crt.held), ("canx", cnx.canx, cnx.bound)):
    ternary = cell.stock(cytosol, "er_pdia3_" + name + "_glc1m9", U)
    start[ternary] = 0 * U
    parts += (
        Access(pool=client).named(name + "_glc1m9_access"),
        Access(pool=ternary).named(name + "_erp57_access"),
        LectinIsomerization(lectin=lectin, client=client, enzyme=active, ternary=ternary,
                            released=cnx.after).named(name + "_erp57_isomerization"),
    )
