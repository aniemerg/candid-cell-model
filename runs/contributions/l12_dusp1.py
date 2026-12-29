"""P28562 RHEA:10684. Optional nuclear DUSP1 pulse.

PMID 18178562 ERK2-GFP localization assays support dephosphorylation
by DUSP1 under sustained PKC signaling with little nuclear anchoring.
Restrict to that context. Use the same doubly modified ERK2 as DUSP7
and collapse phosphotyrosine and phosphothreonine removal into a single
effective completion. No site order or stimulus-independent role implied.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l10_dusp7 import active, erk2, phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearReset(Component):
    source = (
        "Assume import of active ERK2 matches cytosolic DUSP7 loss "
        "at 1 U enzyme. Use reversible active transit so DUSP1 absence "
        "does not trap all ERK2. Allow faster export after reset, "
        "borrowing DUSP7 catalytic scale and assuming rapid exchange "
        "of nuclear phosphate with cytosol. Water and protons buffered."
    )
    cyt_active: Stock = reads_amount(U)
    nuclear_active: Stock = reads_amount(U)
    nuclear_plain: Stock = reads_amount(U)
    cyt_plain: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    partition = share(cyt_active, capacity=limit * cyt_active, grant=proportional)
    access = share(nuclear_active, capacity=limit * nuclear_active, grant=proportional)
    exchange = parameter(0.5 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    hydrolysis = parameter(0.5 / (U * T), nonnegative=True)
    enter = flow(source=cyt_active, target=nuclear_active, rate=exchange * cyt_active)
    leave = flow(source=nuclear_active, target=cyt_active, rate=exchange * nuclear_active)
    reset = cycle(rate=hydrolysis * enzyme * nuclear_active,
                  per_cycle=[move(1, nuclear_active, nuclear_plain), form(2, phosphate)],
                  publish_extent=True)
    export = flow(source=nuclear_plain, target=cyt_plain, rate=release * nuclear_plain)


enzyme = cell.stock(nucleus, "active_dusp1", U)
marked = cell.stock(nucleus, "doubly_phosphorylated_erk2", U)
plain = cell.stock(nucleus, "unphosphorylated_erk2", U)
route = NuclearReset(cyt_active=active, nuclear_active=marked, nuclear_plain=plain,
                     cyt_plain=erk2, enzyme=enzyme, phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(enzyme, 0 * U / T, source="Supply induced DUSP1 as an initial cohort."),
    degradation(enzyme, 0.1 / T, source="Assume lifetime fivefold longer than reference reset."),
)
# Compare MEK1 demand at different nuclear DUSP1 inputs. Count both ERK2
# forms in each compartment, with two phosphates on each active unit.
start: dict[Stock, Quantity] = {enzyme: 0 * U, marked: 0 * U, plain: 0 * U}
