"""Compare surface and secretory cargo completion at fixed SRP input.
One gamma per completed channel, including every occupied site and
retired free channel. Handoff retains existing two-GTP accounting.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_srpsec61 import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Sec61Assembly(Component):
    source = (
        "P60059 PMID 32820719 and 36261522 ribosome-associated SEC61. "
        "Assume one membrane SEC61G per SEC61A/B pair with matching TRAP "
        "capacity. Count partner sets without inferring stable preassembly "
        "order. Assume 1/(U T) encounter like cargo handoff and 2/T free "
        "gamma access. Whole-site loss remains in l06_srpsec61."
    )
    gamma: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(gamma, capacity=ceiling * gamma, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=binding * gamma * partners,
                     per_cycle=[spend(1, gamma), move(1, partners, ready)], publish_extent=True)


gamma = cell.stock(cytosol, "er_free_sec61g", U)
partners = cell.stock(cytosol, "er_sec61ab_trap_partner_sets", U)
parts: tuple[Component, ...] = (
    Sec61Assembly(gamma=gamma, partners=partners, ready=site),
    synthesis(gamma, 0 * U / T, source="Conditional membrane delivery with finite partner sets."),
    degradation(gamma, 0.05 / T, source="Borrow free site 20 T lifetime."),
)
start: dict[Stock, Quantity] = {gamma: 0 * U, partners: 0 * U}
