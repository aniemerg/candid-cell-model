"""Optional Y2-positive surface during the shared external PYY pulse.
PMID 36525977 resolves PYY(3-36)-Y2R-Gi. Mol Pharmacol PII
S0026895X24007181 supports recognition of full-length PYY and
limited affinity changes on N-terminal truncation at human Y2.
Treat Gi2 as the available representative. No new peptide source.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_pyy import released, short
from runs.contributions.l06_spx import SpexinSignal
from runs.contributions.l08_gnai2 import active, resting
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Y2Coupling(SpexinSignal):
    source = (
        "Borrow the Y4 pulse assumptions of 1 U half occupancy, "
        "1 T residence and 1/T exchange at unit inputs. Use equal "
        "efficacy as an estimate. Only free intact ligand can be "
        "truncated. Y4 already shares intact peptide with DPP4."
    )


class Y2Access(Component):
    source = "Allow two unit-rate demands per T on one available peptide site."
    receptor: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(receptor, capacity=limit * receptor, grant=proportional)


free = cell.stock(cytosol, "surface_npy2r", U)
intact = cell.stock(cytosol, "pyy_1_36_bound_npy2r", U)
truncated = cell.stock(cytosol, "pyy_3_36_bound_npy2r", U)
parts: tuple[Component, ...] = (
    Y2Access(receptor=free),
    Y2Coupling(ligand=released, receptor=free, complex_=intact, inactive=resting,
               switched=active, donor=gtp, displaced=gdp).named("intact_pyy_y2"),
    Y2Coupling(ligand=short, receptor=free, complex_=truncated, inactive=resting,
               switched=active, donor=gtp, displaced=gdp).named("short_pyy_y2"),
)
# Compare Y4 and Y2 exchange under matched secretion with varying DPP4.
# Both Y2 complexes retain ligand and receptor through each Gi2 switch.
start: dict[Stock, Quantity] = {free: 0 * U, intact: 0 * U, truncated: 0 * U}
