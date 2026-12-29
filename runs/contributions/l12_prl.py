"""Optional extracellular PRL pulse and transient use of shared coated pits.

R03 P01236 rows 104520, 104534 and 104543 (TAS) support receptor binding,
extracellular ligand and endosomal lumen localization. Cytosol is the
bookkeeping compartment for membrane-facing cohorts, including a finite
amount offered from outside. Stop at entry without receptor renewal or
ligand clearance. All rates and stocks use the illustrative U,T scale.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_dab2 import pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProlactinBinding(Component):
    source = (
        "PMID 15504038, human prolactin and soluble receptor domains by SPR: "
        "borrow ordered recruitment of two receptor equivalents per PRL. "
        "This does not decide surface preassociation. Use equal capture rates "
        "and reversible first binding. Assume committed delivery after the "
        "second engagement. Set times on the scale of a pit exchange."
    )
    offered: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    receptors = share(receptor, capacity=ceiling * receptor, grant=proportional)
    intermediates = share(single, capacity=ceiling * single, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    first = cycle(rate=capture * offered * receptor,
                  per_cycle=[spend(1, offered), spend(1, receptor), form(1, single)])
    release = cycle(rate=off * single,
                    per_cycle=[spend(1, single), form(1, offered), form(1, receptor)])
    second = cycle(rate=capture * single * receptor,
                   per_cycle=[spend(1, single), spend(1, receptor), form(1, ready)])


class ProlactinEntry(Component):
    source = (
        "PMC5496899, differentiating mouse mammary epithelial cells: clathrin "
        "dependent PRL uptake in a supportive matrix context. Hypothesize "
        "sharing of coated pits with other surface cargo. Reserve one unit "
        "of pit-associated adaptor per loaded unit and release it at entry. "
        "DAB2 marks capacity, with no direct PRLR interaction implied. "
        "Assume loading at the αVβ6 proxy rate and mean occupancy of 1 T."
    )
    ready: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=ceiling * available, grant=proportional)
    loading = parameter(0.8 / (U * T), nonnegative=True)
    uptake = parameter(1 / T, nonnegative=True)
    reserve = cycle(rate=loading * ready * available,
                    per_cycle=[spend(1, ready), spend(1, available), form(1, loaded)])
    enter = cycle(rate=uptake * loaded,
                  per_cycle=[spend(1, loaded), form(1, available), form(1, lumen)])


offered = cell.stock(cytosol, "prl_offered", U)
receptor = cell.stock(cytosol, "prlr_free", U)
single = cell.stock(cytosol, "prl_one_prlr", U)
ready = cell.stock(cytosol, "prl_two_prlr", U)
loaded = cell.stock(cytosol, "pit_prl_two_prlr", U)
lumen = cell.stock(cytosol, "endosomal_prl_two_prlr", U)
binding = ProlactinBinding(offered=offered, receptor=receptor, single=single, ready=ready)
entry = ProlactinEntry(ready=ready, available=pit, loaded=loaded, lumen=lumen)
parts: tuple[Component, ...] = (binding, entry)
# Two receptor units can take one ligand unit. No added ligand by default.
# Include loaded in the DAB2 balance and count two PRLR in ready, loaded and lumen.
start: dict[Stock, Quantity] = {
    offered: 0 * U, receptor: 2 * U, single: 0 * U, ready: 0 * U, loaded: 0 * U, lumen: 0 * U,
}
