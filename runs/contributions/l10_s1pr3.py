"""Q99500. At fixed SPNS2 delivery compare S1PR1-Gi2 and
GNA11 exchange across S1PR3 pulses. Count one S1P per occupied
receptor protected from PLPP3. Each GNA11 exchange releases GDP
and retains one GTP until reset. No integrin or barrier outcome
inferred from the receptor pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_spx import SpexinSignal
from runs.contributions.l08_s1pr1 import outside_s1p, gtp, gdp
from runs.contributions.l11_rgs3 import active, resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SphingolipidGq(SpexinSignal):
    source = (
        "PMC8189593 agonist-bound S1PR3 and Gq/11 coupling. Select "
        "a GNA11-accessible surface fraction, excluding Gi and G12/13 "
        "outputs. Borrow S1PR1 binding 1/(U T), 2 T residence and "
        "unit-input 1/T exchange. Stable surface cohort over pulse."
    )


free = cell.stock(cytosol, "free_surface_s1pr3", U)
bound = cell.stock(cytosol, "s1p_bound_s1pr3", U)
parts: tuple[Component, ...] = (
    SphingolipidGq(ligand=outside_s1p, receptor=free, complex_=bound, inactive=resting,
                   switched=active, donor=gtp, displaced=gdp, off_rate=0.5 / T),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
