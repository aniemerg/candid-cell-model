"""A pulse of pretagged PRP3 competes with U6 for SART3.

R03 Q13107 GO:0004843 and GO:0000244. PMID 20595234 supports
nonproteolytic K63-linked modification by PRP19 and removal by
USP4–SART3. Model one terminal ubiquitin released per edit from
a minimal diubiquitin cohort. Count residual monoubiquitylated PRP3
separately before full editing. Chain length and order are assumptions.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_u46 import sart3
from runs.contributions.l09_ube2t import released
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Recruitment(Component):
    source = (
        "PMID 20595234. Assume SART3 cannot recruit U6 and an additional "
        "PRP3 client simultaneously. Use the U6 capture scale of 2 per U "
        "per T. Return SART3 upon full removal."
    )
    target: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * target * carrier,
                    per_cycle=[spend(1, target), spend(1, carrier), form(1, complexed)])


class PrpEditing(Component):
    source = (
        "Q13107. Assume equal 1 T removal times at 1 U of active USP4 "
        "for the two cleavage steps. No ATP-free donor regeneration."
    )
    enzyme: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    ubiquitin: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * T), nonnegative=True)
    trim = cycle(rate=efficiency * enzyme * double,
                 per_cycle=[spend(1, double), form(1, single), form(1, ubiquitin)])
    detach = cycle(rate=efficiency * enzyme * single,
                   per_cycle=[spend(1, single), form(1, product), form(1, carrier), form(1, ubiquitin)])


enzyme = cell.stock(nucleus, "active_usp4", U)
target = cell.stock(nucleus, "prp3_diub", U)
double = cell.stock(nucleus, "sart3_prp3_diub", U)
single = cell.stock(nucleus, "sart3_prp3_monoub", U)
product = cell.stock(nucleus, "edited_prp3", U)
capture = Recruitment(target=target, carrier=sart3, complexed=double).named("usp4_recruitment")
edit = PrpEditing(enzyme=enzyme, double=double, single=single, product=product,
                  carrier=sart3, ubiquitin=released)
parts: tuple[Component, ...] = (
    capture, edit, Access(pool=sart3).named("sart3_access"),
    synthesis(enzyme, 0.1 * U / T, source="Assume replacement at 1 U active USP4."),
    degradation(enzyme, 0.1 / T, source="Borrow 10 T USP1 lifetime."),
)
# Extra PRP3 pulse outside existing U4 particles. Double and single count
# in SART3 balance. Single + twice product measures liberated ubiquitin.
start: dict[Stock, Quantity] = {
    enzyme: 1 * U, target: 0 * U, double: 0 * U, single: 0 * U, product: 0 * U,
}
