"""Q9H0W8 GO:2000622 and CPX-2827 roster. Human cryo-EM
(doi:10.1038/s41422-019-0255-3) supports an inhibited trimer.
Separate its formation from activation. Do not require a particular
SMG9 nucleotide transition. Treat residual SMG1 and SMG8 as a partner
set, without claiming a stable isolated binary complex.

Only l04_smg1 supplies and retires whole complexes. Redistribution
conserves SMG9 across free, inhibited, active and UPF1-docked states.
Add matched free subunit pulses or vary SMG9 alone at fixed partner
supply. Assume 1 T assembly at unit amounts, equal activation and
dissociation hazards, and slower return to inhibition than docking."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow, proportional, share
from runs.contributions.l04_smg1 import active


class Smg9Exchange(Component):
    source = __doc__
    smg9: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    activation = parameter(0.5 / T, nonnegative=True)
    inhibition = parameter(0.1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(inhibited, capacity=ceiling * inhibited, grant=proportional)
    assemble = cycle(
        rate=binding * smg9 * partners,
        per_cycle=[spend(1, smg9), spend(1, partners), form(1, inhibited)],
    )
    disassemble = cycle(
        rate=escape * inhibited,
        per_cycle=[spend(1, inhibited), form(1, smg9), form(1, partners)],
    )
    activate = flow(source=inhibited, target=active, rate=activation * inhibited, publish_total=True)
    inhibit = flow(source=active, target=inhibited, rate=inhibition * active)


smg9 = cell.stock(cytosol, "free_smg9", U)
partners = cell.stock(cytosol, "smg1_smg8_partner_sets", U)
inhibited = cell.stock(cytosol, "inhibited_smg1c", U)
reaction = Smg9Exchange(
    smg9=smg9,
    partners=partners,
    inhibited=inhibited,
    active=active,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    smg9: 0 * U,
    partners: 0 * U,
    inhibited: 0 * U,
}
