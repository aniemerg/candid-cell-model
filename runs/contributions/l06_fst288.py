"""P08476. Compare free ACVR2A and ALK4 recruitment at fixed
activin A with differing BMP1-mediated myostatin release. In
the shared extracellular pulse each half complex holds one FST288,
each wrapped dimer two. Neither ligand is destroyed by capture.
Track each dimer across carrier complexes and receptor assemblies.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_activin_a import ligand as activin
from runs.contributions.l12_mstn import ligand as myostatin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FollistatinCapture(Component):
    source = (
        "PMC2738701 myostatin:FST288 crystal structure and activin A "
        "comparison. Two antagonists cover receptor sites. Assume even "
        "one blocks full type II pair capture. Borrow 1/(U T) ActRIIA "
        "encounter per step and 0.5/T initial escape. Treat completed "
        "complex as stable in this short pulse. Equal rates are a null "
        "comparison, with heparan binding and clearance omitted."
    )
    antagonist: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    half: Stock = reads_amount(U)
    wrapped: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    engage = cycle(rate=binding * antagonist * dimer,
                   per_cycle=[move(1, dimer, half), spend(1, antagonist)])
    release = cycle(rate=escape * half,
                    per_cycle=[move(1, half, dimer), form(1, antagonist)])
    enclose = cycle(rate=binding * antagonist * half,
                    per_cycle=[move(1, half, wrapped), spend(1, antagonist)], publish_extent=True)


free = cell.stock(cytosol, "external_fst288", U)
parts: tuple[Component, ...] = (Access(pool=free).named("external_fst288_access"),)
start: dict[Stock, Quantity] = {free: 0 * U}
for label, ligand in (("activin_a", activin), ("myostatin", myostatin)):
    half = cell.stock(cytosol, label + "_one_fst288", U)
    wrapped = cell.stock(cytosol, label + "_two_fst288", U)
    start.update({half: 0 * U, wrapped: 0 * U})
    parts += (
        Access(pool=ligand).named(label + "_extracellular_access"),
        Access(pool=half).named(label + "_one_fst288_access"),
        FollistatinCapture(antagonist=free, dimer=ligand, half=half,
                           wrapped=wrapped).named(label + "_fst288_capture"),
    )
