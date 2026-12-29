"""At fixed MKP5 a p38 pulse can transiently spare JNK activity toward
MARCKSL1. Increasing MKP5 also shortens p38 access to KHSRP. Track just
the first tyrosine hydrolysis, retaining a threonine phosphate on each
product. MKK4 or DUSP16 can act on the shared primed JNK. Leave primed
p38 unresolved during the pulse. Buffer water and protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_marcksl1 import jnk
from runs.contributions.l04_ksrp import active as p38
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_lzk import primed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MkpFive(Component):
    source = (
        "Q9Y6W6 RHEA:10684. PMID 10391943 reports JNK and p38 "
        "inactivation with preference for p38. Assume competing substrates, "
        "twice the effective affinity for pooled p38, JNK midpoint 1 U "
        "and maximum 1/T. Borrow tyrosine-first order from l11_dusp16."
    )
    enzyme: Stock = reads_amount(U)
    jnk: Stock = reads_amount(U)
    p38: Stock = reads_amount(U)
    mono_j: Stock = reads_amount(U)
    mono_p: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    preference = parameter(2, nonnegative=True)
    _scale = turnover * enzyme / (1 * U + jnk + preference * p38)
    release_j = cycle(rate=_scale * jnk, per_cycle=[move(1, jnk, mono_j), form(1, pi)],
                      publish_extent=True)
    release_p = cycle(rate=_scale * preference * p38,
                      per_cycle=[move(1, p38, mono_p), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_cytosolic_dusp10", U)
mono = cell.stock(cytosol, "pthr_p38_alpha_beta", U)
route = MkpFive(enzyme=active, jnk=jnk, p38=p38, mono_j=primed, mono_p=mono, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route, Access(pool=p38).named("active_p38_access"),
    synthesis(active, 0 * U / T, source="Optional cytosolic MKP5 pulse."),
    degradation(active, 0.1 / T, source="Borrow illustrative DUSP16 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, mono: 0 * U}
