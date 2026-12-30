"""P10586 GO:0005001 and GO:0004725, inferred phosphatase activity.

Recombinant rat hepatic phosphatase comparison PMID 1599438 motivates
testing surface INSR as a human LAR substrate without assigning exclusive
specificity. Only the one modeled phosphotyrosine is removed. Retain
ligand and allow ATP-dependent reactivation. Internal receptors are
outside this route. Existing GLUT4 release reads the active fraction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l06_insr import active, bound
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LarReset(Component):
    source = (
        "Assume preactivated surface LAR at the cytosolic face. Match "
        "l06_insr uptake at unit pits and enzyme, allowing both demands "
        "up to a combined 2/T. Hydrolysis water buffered."
    )
    enzyme: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    liganded: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(phosphorylated, capacity=limit * phosphorylated, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    remove = cycle(rate=activity * enzyme * phosphorylated,
                   per_cycle=[move(1, phosphorylated, liganded), form(1, pi)], publish_extent=True)


lar = cell.stock(cytosol, "active_surface_ptprf", U)
route = LarReset(enzyme=lar, phosphorylated=active, liganded=bound, pi=phosphate_c)
supply = synthesis(lar, 0 * U / T, source="No continuing delivery in this optional surface pulse.")
loss = degradation(lar, 0.1 / T, source="Assume surface activity persists for 10 T on average.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {lar: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_ptprf = measured_lifetime("PTPRF", lar)
parts = life_ptprf.renew(parts)
start.update(life_ptprf.start)
