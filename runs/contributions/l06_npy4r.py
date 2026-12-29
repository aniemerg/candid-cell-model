"""Compare DPP4 truncation with and without a surface Y4 cohort.
Count intact free, Y4-bound and truncated PYY once each after secretion.
Each Gi2 switch exchanges one free GTP for GDP without spending the peptide.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, share
from runs.contributions.l02_pyy import released
from runs.contributions.l06_spx import SpexinSignal
from runs.contributions.l08_gnai2 import active, resting
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PeptideY4(SpexinSignal):
    source = (
        "UniProt P50391, PMID 7493937 and PMID 16687037 support Y4 signaling "
        "and PYY(1-36) recognition. Assume a Gi2 representative, transient "
        "protection from DPP4 while occupied and no other agonists in this pulse. "
        "Reuse the single-site SPX kinetics illustratively (1 U half occupancy, "
        "1 T residence, 1/T exchange at unit pools). Allow two unit-rate "
        "demands for free peptide per T. Gi2 allocation belongs to S1PR1."
    )
    limit = parameter(2 / T, nonnegative=True)
    access = share(SpexinSignal.ligand, capacity=limit * SpexinSignal.ligand, grant=proportional)


free = cell.stock(cytosol, "surface_npy4r", U)
bound = cell.stock(cytosol, "pyy_1_36_bound_npy4r", U)
signal = PeptideY4(ligand=released, receptor=free, complex_=bound, inactive=resting,
                   switched=active, donor=gtp, displaced=gdp)
parts: tuple[Component, ...] = (signal,)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
