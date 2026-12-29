"""Compare matched GNA11-GDP pulses with and without extracellular SPX.

Count bound SPX once in both the ligand and receptor totals. Each exchange
moves one GNA11 and trades one free GTP for one GDP before l11_rgs3 reset.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_rgs3 import active, resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpexinSignal(Component):
    source = (
        "Q9BT56 rows 651581, 651583-4 and PMID 24517231 support SPX signaling. "
        "PMC4764904 supports GALR2 Gq/11 coupling. Use GNA11 as the shared "
        "family representative with access allocated by l12_grm1. Assume "
        "a closed surface cohort, one effective site, half occupancy at 1 U "
        "free SPX, mean residence 1 T and unit-pool exchange matching GRM1. "
        "No GALR3 branch or receptor turnover over this pulse."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    switched: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    on_rate = parameter(1 / (U * T), nonnegative=True)
    off_rate = parameter(1 / T, nonnegative=True)
    coupling = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=on_rate * ligand * receptor,
                 per_cycle=[spend(1, ligand), move(1, receptor, complex_)])
    release = cycle(rate=off_rate * complex_,
                    per_cycle=[form(1, ligand), move(1, complex_, receptor)])
    exchange = cycle(rate=coupling * complex_ * inactive * donor,
                     per_cycle=[move(1, inactive, switched), move(1, donor, displaced)],
                     publish_extent=True)


# As in l11_eaat2, outside denotes a distinct bath handle on the cytosol ledger.
outside = cell.stock(cytosol, "spexin_outside", U)
free = cell.stock(cytosol, "surface_galr2", U)
bound = cell.stock(cytosol, "spexin_galr2", U)
signal = SpexinSignal(ligand=outside, receptor=free, complex_=bound, inactive=resting,
                      switched=active, donor=gtp, displaced=gdp)
parts: tuple[Component, ...] = (signal,)
start: dict[Stock, Quantity] = {outside: 0 * U, free: 1 * U, bound: 0 * U}
