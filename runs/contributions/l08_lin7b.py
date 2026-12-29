"""Optional LIN7-sensitive interpretation of the synthetic surface pulse.

PMID 10228153, polarized MDCK cells, BGT-1: LIN-7 interaction supports
basolateral retention after delivery. Borrow the retention phenotype only.
Neither LIN7B specificity nor a requirement for Mint1 follows from it.
Apply the illustrative pulse in isolation from other surface inputs because
the pooled surface stock cannot distinguish their eligibility.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l11_cargo import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LinRetention(Component):
    source = (
        "CPX-7743 Complex properties, ECO:0005547. Assume CASK-Mint1 cores "
        "present an L27 site to LIN7B. Count effective site sets because the "
        "roster leaves stoichiometry open. No CASK catalytic step inferred. "
        "Bound surface cargo remains outside MYO6 uptake until released."
    )
    core: Stock = reads_amount(U)
    lin: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    # Assembly and capture on a 1 T scale at unit availability. Longer
    # occupied lifetime (4 T) lets retention compete with repeated uptake.
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(cargo, capacity=ceiling * cargo, grant=proportional)
    assemble = cycle(rate=association * core * lin,
                     per_cycle=[spend(1, core), spend(1, lin), form(1, vacant)])
    split = cycle(rate=dissociation * vacant,
                  per_cycle=[spend(1, vacant), form(1, core), form(1, lin)])
    bind = cycle(rate=binding * vacant * cargo,
                 per_cycle=[spend(1, vacant), spend(1, cargo), form(1, retained)])
    free = cycle(rate=release * retained,
                 per_cycle=[spend(1, retained), form(1, vacant), form(1, cargo)])


core = cell.stock(cytosol, "cask_mint1_cores", U)
lin = cell.stock(cytosol, "available_lin7b", U)
vacant = cell.stock(cytosol, "lin7b_scaffold_sites", U)
retained = cell.stock(cytosol, "lin7b_retained_surface_cargo", U)
retention = LinRetention(core=core, lin=lin, vacant=vacant, cargo=surface, retained=retained)
parts: tuple[Component, ...] = (retention,)
# Add 1 U each of core and lin for a closed scaffold pulse. Include retained
# once in surface cargo and once in each scaffold partner balance.
start: dict[Stock, Quantity] = {core: 0 * U, lin: 0 * U, vacant: 0 * U, retained: 0 * U}
