"""Conditional colocalization of active cathepsin L, hurpin and dynamin.

R03 Q9UIV8 rows 746908 and 746912. Recombinant human cathepsin L and
hurpin, PMID 12809493: inhibition stoichiometry 1.7, association rate
4.6e5 M^-1 s^-1. Represent 0.7 nontrapping cuts per successful trap,
assuming equal access. Borrow only the ratio. PMC1934589 podocyte work
motivates the GTP-bound unassembled dynamin cohort. Simultaneous exposure
is hypothetical, with no constitutive cytosolic cathepsin activity assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Inhibition(Component):
    source = (
        "Q9UIV8. Irreversible trap over 4 T. Choose 1 T inhibition "
        "at 1 U serpin since no local concentration scale is known."
    )
    enzyme: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    trapped: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    excess = parameter(0.7, nonnegative=True)
    trap = cycle(rate=binding * enzyme * inhibitor,
                 per_cycle=[spend(1, enzyme), spend(1, inhibitor), form(1, trapped)])
    escape = flow(source=inhibitor, target=spent, rate=excess * binding * enzyme * inhibitor)


class GtpCycle(Component):
    source = (
        "PMC1934589. Assume uncleaved protein returns after one pooled "
        "assembly and GTP hydrolysis step. Track only this GTPase cycle. "
        "Assume nucleotide returns intact upon cleavage, fragments excluded "
        "from subsequent cycles. Unit inputs give 1 U/T on each route."
    )
    enzyme: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    triphosphate: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=loading * idle * triphosphate,
                 per_cycle=[spend(1, idle), spend(1, triphosphate), form(1, loaded)])
    cut = cycle(rate=cleavage * enzyme * loaded,
                per_cycle=[spend(1, loaded), form(1, fragments), form(1, triphosphate)])
    use = cycle(rate=turnover * loaded,
                per_cycle=[spend(1, loaded), form(1, idle), form(1, diphosphate), form(1, phosphate)],
                publish_extent=True)


enzyme = cell.stock(cytosol, "accessible_cytosolic_ctsl", U)
inhibitor = cell.stock(cytosol, "free_serpinb13", U)
trapped = cell.stock(cytosol, "serpinb13_ctsl", U)
spent = cell.stock(cytosol, "cleaved_serpinb13", U)
idle = cell.stock(cytosol, "exchange_ready_dynamin", U)
loaded = cell.stock(cytosol, "unassembled_gtp_dynamin", U)
fragments = cell.stock(cytosol, "cleaved_dynamin_equivalents", U)
inhibition = Inhibition(enzyme=enzyme, inhibitor=inhibitor, trapped=trapped, spent=spent)
demand = GtpCycle(enzyme=enzyme, idle=idle, loaded=loaded, fragments=fragments,
                  triphosphate=gtp, diphosphate=gdp, phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    inhibition, demand, Access(pool=inhibitor).named("serpinb13_access"),
    Access(pool=loaded).named("dynamin_access"),
)
# Closed short pulses with no replacement. Free + trapped counts enzyme.
# Loaded contributes to both dynamin and the shared guanine nucleotide pool.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (enzyme, inhibitor, trapped, spent, idle, loaded, fragments)
}
