"""Compare SLC9A3 surface time with equal apical pulses and varied SGK2.

Keep Na/H antiport solely in l01_mast2. Count coated NHE3 in transporter
and clathrin totals, and phosphorylated cargo in the phosphate balance.
Follow repeated Na/H exchange and competition with AP1B for clathrin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_mast2 import carrier, modified
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l08_sgk2 import reserve
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ExchangerRetrieval(Component):
    source = (
        "P48764 RHEA:29419. PMID 10608808 tagged NHE3 in CHO cells "
        "supports clathrin-mediated uptake to recycling endosomes. "
        "Extrapolate to epithelial surface with one clathrin equivalent "
        "per cargo, equal capture regardless of phosphorylation and "
        "rapid mark removal on return. Assume permissive dynamin and "
        "coat disassembly, 2 T unit-coat residence before entry and "
        "1 T onward transit as for SGK2. Share with MAST2 above 2/T."
    )
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    modified_load: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    recycling = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * free * coat,
                    per_cycle=[move(1, free, loaded), spend(1, coat)])
    capture_marked = cycle(rate=binding * marked * coat,
                           per_cycle=[move(1, marked, modified_load), spend(1, coat)])
    recover = cycle(rate=recycling * loaded,
                    per_cycle=[move(1, loaded, returned), form(1, coat)], publish_extent=True)
    reset = cycle(rate=recycling * modified_load,
                  per_cycle=[move(1, modified_load, returned), form(1, coat), form(1, pi)], publish_extent=True)


loaded = cell.stock(cytosol, "clathrin_nhe3", U)
marked = cell.stock(cytosol, "clathrin_phospho_nhe3", U)
route = ExchangerRetrieval(free=carrier, marked=modified, coat=lattice, loaded=loaded,
                           modified_load=marked, returned=reserve, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {loaded: 0 * U, marked: 0 * U}
