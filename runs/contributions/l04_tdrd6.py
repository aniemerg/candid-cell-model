"""Short-interval UPF1 partition in a conditional germ-cell state.

O60522 GO:0033391 ISS 56870. Mouse spermatid localization experiments
(PMC4858158) support TDRD6-dependent UPF1 recruitment to chromatoid
bodies. Extrapolate localization only to a human scenario. Sites count
effective scaffold capacity, without implying direct binding. The study
distinguished long-UTR surveillance from exon-junction-dependent decay.
Do not infer either pathway's net output from this partition alone.

Compare 0 and 0.25 U available sites against the shared 0.5 U UPF1
reference without added qualifying RNA. Track the mobile fraction seen
by SMG1. Sites plus occupied sites stay constant. Include bound UPF1
alongside free, docked, phosphorylated and SMG5/7-bound pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_smg1 import upf1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChromatoidPartition(Component):
    source = (
        "PMC4858158. Assume one UPF1 per effective site. Borrow SMG1's "
        "1 T handoff for residence and 2/T access limit for competition. "
        "Assume 1/T entry at unit scaffold capacity."
    )
    mobile: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(mobile, capacity=ceiling * mobile, grant=proportional)
    enter = cycle(
        rate=capture * mobile * site,
        per_cycle=[spend(1, mobile), spend(1, site), form(1, bound)],
    )
    leave = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, mobile), form(1, site)],
    )


sites = cell.stock(cytosol, "tdrd6_chromatoid_sites", U)
bound = cell.stock(cytosol, "chromatoid_upf1", U)
partition = ChromatoidPartition(mobile=upf1, site=sites, bound=bound)
parts: tuple[Component, ...] = (partition,)
# Generic state has no added chromatoid compartment capacity.
start: dict[Stock, Quantity] = {sites: 0 * U, bound: 0 * U}
