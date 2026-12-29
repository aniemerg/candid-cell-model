"""Reactome R-HSA-450551. PMID 16556936 reports AUF1 association
with Hsc70 and cap factors in cells, with direct eIF4G binding in
vitro. Resolve this subset of complexes only, assuming sequential
capture of a recruitable HSPA8 from the same cytosolic pool as CMA.
Assume a finite AUF1 pulse and exclusive use of bound partners while
assembled. Borrow MAP1B 2/(U T) binding and 0.5/T release rates.
No PABP occupancy, hydrolysis or RNA decay follows automatically.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l05_cap import CapPartner, scaffold
from runs.contributions.l02_lamp2a import hspa8
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AUF1Assembly(CapPartner):
    source = __doc__


class AUF1Access(Component):
    source = "Assume release and capture share a 3/T encounter ceiling."
    pool: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


free = cell.stock(cytosol, "free_auf1", U)
pair = cell.stock(cytosol, "auf1_eif4g", U)
complexed = cell.stock(cytosol, "auf1_eif4g_hsc70", U)
parts: tuple[Component, ...] = (
    AUF1Assembly(cap=free, partner=scaffold, occupied=pair).named("auf1_scaffold"),
    AUF1Assembly(cap=pair, partner=hspa8, occupied=complexed).named("auf1_hsc70"),
    AUF1Access(pool=scaffold).named("eif4g_access"),
    AUF1Access(pool=pair).named("auf1_pair_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, pair: 0 * U, complexed: 0 * U}
