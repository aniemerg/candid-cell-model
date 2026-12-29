"""At fixed MAP1B pulse add CP message and follow initiation on both.
One blocked complex removes a CP template from loop formation and an
unprimed 4E-BP1 from l06_bp1_priming. Include this state in both totals.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l06_bp1_priming import free
from runs.contributions.l06_cp_loop import message
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CpRepression(CapPartner):
    source = (
        "Q13541 GO:0008190 and PMID 7935836. Model hypophosphorylated "
        "4E-BP1 and eIF4G as mutually exclusive on cap-bound eIF4E. "
        "Apply to an accessible CP cap as an illustrative second target "
        "with PABP retained. Borrow 2/(U T) association and 0.5/T "
        "release from l05_cap. Omit phosphorylation during this short "
        "binding interval, retaining the MAP1B priming route."
    )


class CompetingCaps(Component):
    source = "Allow two unit capture requests at 2/T each across templates and cap partners."
    template: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    caps = share(template, capacity=ceiling * template, grant=proportional)
    proteins = share(inhibitor, capacity=ceiling * inhibitor, grant=proportional)


bound = cell.stock(cytosol, "cp_eif4e_pabp_4ebp1", U)
block = CpRepression(cap=message, partner=free, occupied=bound)
parts: tuple[Component, ...] = (CompetingCaps(template=message, inhibitor=free), block)
start: dict[Stock, Quantity] = {bound: 0 * U}
