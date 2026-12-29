"""Partition extracellular MCH between Gi and PLC receptor routes.

Q99705, PMID 38710677 supports human MCHR1-Gi coupling versus
MCHR2-Gq. Use the shared membrane Gi2 reporter without claiming
isoform specificity. Assume one MCH per available MCHR1. Restrict
to the early Gi branch, omitting other couplings and internalization.

At fixed ligand compare MCHR2-dependent PIP2 cleavage and Gi2
exchange across MCHR1 inputs. Count MCH in free and both receptor-
bound pools. Follow Gi2 and its nucleotides through l08_gnai2.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_mchr2 import ligand
from runs.contributions.l06_pac1 import PeptideAccess
from runs.contributions.l06_spx import SpexinSignal
from runs.contributions.l08_gnai2 import active, resting
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MCHGiExchange(SpexinSignal):
    source = (
        "Borrow the SpexinSignal 1 T unit-input binding, release and "
        "exchange times. Assume the same effective peptide access as "
        "PAC1 at two uses per T. No measured receptor potency."
    )


free = cell.stock(cytosol, "surface_mchr1", U)
bound = cell.stock(cytosol, "mch_mchr1", U)
parts: tuple[Component, ...] = (
    PeptideAccess(available=ligand).named("mch_access"),
    MCHGiExchange(ligand=ligand, receptor=free, complex_=bound,
                  inactive=resting, switched=active, donor=gtp, displaced=gdp),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
