"""Reactome R-HSA-446322. Two orders of recruitment to a focal adhesion.

Trace shared tail capture with and without a finite paxillin cohort. Count
both PXN complexes toward alpha-IPP, the ternary toward beta1 as well.
Keep short-lived PXN assemblies outside the bundled pool until PXN leaves.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l01_ilk_beta1 import docked
from runs.contributions.l01_ipp import free
from runs.contributions.l12_krit1 import tail
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PaxillinContact(Component):
    source = (
        "PMID 18940607, LD1/2/4 share a PARVA CH2 site. Lump alternative "
        "orientations into one effective contact per paxillin. Assume this "
        "site remains available in IPP with ILK engaging beta1 (PMID "
        "20005845). Match beta1 docking rates in either order, independent "
        "sites with no assumed cooperativity."
    )
    partner: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * partner * scaffold,
                 per_cycle=[spend(1, partner), spend(1, scaffold), form(1, occupied)],
                 publish_extent=True)
    unbind = cycle(rate=release * occupied,
                   per_cycle=[spend(1, occupied), form(1, partner), form(1, scaffold)])


class PaxillinPartition(Component):
    source = "Borrow the beta1 IPP ceiling for alternative assembly and exit paths."
    mobile: Stock = reads_amount(U)
    binary: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    pxn_access = share(mobile, capacity=ceiling * mobile, grant=proportional)
    binary_access = share(binary, capacity=ceiling * binary, grant=proportional)
    joint_access = share(joint, capacity=ceiling * joint, grant=proportional)


pxn = cell.stock(cytosol, "adhesion_paxillin", U)
binary = cell.stock(cytosol, "pxn_cpx10313", U)
joint = cell.stock(cytosol, "beta1_pxn_cpx10313", U)
parts: tuple[Component, ...] = (
    PaxillinContact(partner=pxn, scaffold=free, occupied=binary).named("pxn_ipp"),
    PaxillinContact(partner=pxn, scaffold=docked, occupied=joint).named("pxn_beta1_ipp"),
    PaxillinContact(partner=tail, scaffold=binary, occupied=joint).named("beta1_pxn_ipp"),
    PaxillinPartition(mobile=pxn, binary=binary, joint=joint),
)
start: dict[Stock, Quantity] = {pxn: 0 * U, binary: 0 * U, joint: 0 * U}
