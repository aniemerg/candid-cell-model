"""R-HSA-6786606 specifies two [4Fe-4S] clusters per CDKAL1.
Q5VV42, PMID 20584901. Follow ER-associated protein on its
cytosolic face. Redirect a fraction of existing replacement
through sequential cofactor loading. Count apo, one-cluster and
active forms once each. Effective delivery from a closed cytosolic
cluster pulse absorbs trafficking and redox costs, distinct from
matrix assembly and CDKAL1's transferable sulfur. No recycling of
clusters on degradation. Compare lysyl-tRNA charging through
l05_kars1 at fixed KEOPS input. Free subunits wait without loss
on the short loading interval.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, external, flow, form, parameter, proportional, reads_amount, reads_flow, share, spend
from runs.contributions import l04_cdkal1 as c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import Synthesis

supply = next(p for p in c.parts if isinstance(p, Synthesis))
replacement_rate = supply.rate


class ClusterLoading(Component):
    source = "Assume 1/T per encounter at unit donor. Two slots, order unresolved."
    supply: Flow = reads_flow(U / T)
    donor: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    fraction = parameter(0, within=(0, 1))
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(donor, capacity=ceiling * donor, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    redirect = control(target=supply, replace=supply.baseline * (1 - fraction))
    # Only the control receives the baseline. Read its actual synthesis
    # parameter here too, so the two branches follow the same overrides.
    incoming = flow(source=external("implicit_protein_supply"), target=apo,
                    rate=replacement_rate * fraction, publish_total=True)
    first = cycle(rate=binding * donor * apo,
                  per_cycle=[spend(1, donor), spend(1, apo), form(1, partial)])
    second = cycle(rate=binding * donor * partial,
                   per_cycle=[spend(1, donor), spend(1, partial), form(1, active)], publish_extent=True)


donor = cell.stock(cytosol, "deliverable_4fe4s_clusters", U)
apo = cell.stock(cytosol, "apo_cdkal1", U)
partial = cell.stock(cytosol, "cdkal1_single_cluster", U)
route = ClusterLoading(supply=supply.produce, donor=donor, apo=apo, partial=partial, active=c.active)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {donor: 0 * U, apo: 0 * U, partial: 0 * U}
