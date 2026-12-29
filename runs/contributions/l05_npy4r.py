"""PMID 7493937 cloned human Y4 binding Ki 9.9 nM NPY versus
1.44 nM PYY. Use only the ratio, assuming the same extracellular
volume, similar off rates and simple competition. Model a brief
intact NPY pulse at a Y4-positive boundary. Exclude pancreatic
polypeptide, Y1 and further NPY processing during this window.

Compare free PYY available to DPP4 and summed Gi2 exchange. Count
each ligand in its own occupied state and both complexes in receptor
totals. Binding measurements do not establish relative efficacy.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_npy4r import free, active, resting, gtp, gdp
from runs.contributions.l06_spx import SpexinSignal
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NpyY4(SpexinSignal):
    source = (
        "P50391. Borrow l06_npy4r Gi2 coupling of 1/T at unit GTP and "
        "Gi2-GDP and 1 T residence. Scale the PYY 1/(U T) association "
        "by inverse relative Ki. Equal efficacy per occupied receptor assumed."
    )


npy = cell.stock(cytosol, "outside_npy_1_36", U)
bound = cell.stock(cytosol, "npy_1_36_bound_npy4r", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("y4_ligand_choice"),
    NpyY4(ligand=npy, receptor=free, complex_=bound, inactive=resting,
          switched=active, donor=gtp, displaced=gdp, on_rate=(1.44 / 9.9) / (U * T)),
)
start: dict[Stock, Quantity] = {npy: 0 * U, bound: 0 * U}
