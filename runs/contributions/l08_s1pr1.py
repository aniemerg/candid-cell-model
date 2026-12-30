"""Use extracellular S1P from l06_plpp3, separate from cytosolic SPHK output.

P21453 row 201912 (IDA). PMID 35412894 resolves human S1PR1 bound
to d18:1 S1P and Gi. Treat the supplied outer cohort as this species.
Sharing a Gi2 pool with ADORA1 is an isoform and coexpression assumption.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_plpp3 import outside_s1p
from runs.contributions.l08_gnai2 import active, resting
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LipidSignal(Component):
    source = (
        "Assume one S1P per receptor and transient protection from extracellular "
        "dephosphorylation. Retain ligand during nucleotide exchange. Return "
        "Gi2 through its existing intrinsic and RGS17 reactions. Omit receptor "
        "internalization and turnover over a short pulse."
    )
    ligand: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    # Match PLPP3 at unit receptor and ADORA1 at unit occupancy.
    # Allow slower release over a synthetic 2 T mean residence.
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    # The PLPP3 owner allocates extracellular S1P to binding and hydrolysis.
    complexes = share(ready, capacity=ceiling * ready, grant=proportional)
    engage = cycle(rate=binding * vacant * ligand,
                   per_cycle=[spend(1, vacant), spend(1, ligand), form(1, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, vacant), form(1, ligand)])
    signal = cycle(rate=exchange * bound * ready * donor,
                   per_cycle=[move(1, ready, activated), move(1, donor, displaced)],
                   publish_extent=True)


vacant = cell.stock(cytosol, "free_surface_s1pr1", U)
bound = cell.stock(cytosol, "s1p_bound_s1pr1", U)
route = LipidSignal(ligand=outside_s1p, vacant=vacant, bound=bound, ready=resting,
                    activated=active, donor=gtp, displaced=gdp)
parts: tuple[Component, ...] = (route,)
# Supply receptor and external S1P with the Gi2 pulse. Count bound S1P in
# the base balance and add signal extent to total Gi2 activation.
start: dict[Stock, Quantity] = {vacant: 0 * U, bound: 0 * U}
