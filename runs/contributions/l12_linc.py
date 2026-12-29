"""Finite nuclear-envelope links accessible from the cytosol.

Count SUN1 and nesprin-3α subunits, intact 6:6 nodes, and IF-associated
plectin equivalents. Resolve only the cytosolic face of the envelope.
Follow closed structural cohorts over the comparison, ignoring renewal.
Starts and rates are assumptions on the illustrative U, T scale. Rates
allow appreciable redistribution within 4 T and have no mapping to seconds.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LincAssembly(Component):
    source = (
        "R03 CPX-7673 ComplexTab 1160 (ECO:0005546, paralogy). Borrow the "
        "6:6 topology from recombinant SUN-KASH structural work (PMID 33393904, "
        "e.g. SUN1-KASH4 PDB 6R16). Unverified for SYNE3. Count one node per "
        "six of each subunit. Approximate assembly as encounters between two "
        "available sets of six, with no breakdown over this short window."
    )
    sun: Stock = reads_amount(U)
    syne: Stock = reads_amount(U)
    nodes: Stock = reads_amount(U)
    association = parameter(0.8 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=association * sun * syne * (1 / 36),
        per_cycle=[spend(6, sun), spend(6, syne), form(1, nodes)],
    )


class PlectinPartition(Component):
    source = (
        "Wilhelmsen et al., PMID 16330710: nesprin-3α recruits plectin, "
        "with mouse TM-4 cell observations suggesting competition with F-actin. "
        "Test that qualitative direction in human cells. Treat filament as a "
        "proxy for binding opportunities. Assume one effective IF-plectin "
        "contact per node and a shared redistribution ceiling. Count potential "
        "load paths only, without specifying tension or filament alignment."
    )
    polymer: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    on_actin: Stock = reads_amount(U)
    nodes: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    sharing = share(mobile, capacity=ceiling * mobile, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    anchor = parameter(1 / (U * T), nonnegative=True)
    off_actin = parameter(0.4 / T, nonnegative=True)
    off_node = parameter(0.2 / T, nonnegative=True)
    bind = flow(source=mobile, target=on_actin, rate=capture * polymer * mobile)
    release = flow(source=on_actin, target=mobile, rate=off_actin * on_actin)
    engage = cycle(
        rate=anchor * nodes * mobile,
        per_cycle=[spend(1, nodes), spend(1, mobile), form(1, linked)],
    )
    detach = cycle(
        rate=off_node * linked,
        per_cycle=[spend(1, linked), form(1, nodes), form(1, mobile)],
    )


sun = cell.stock(cytosol, "envelope_sun1", U)
syne = cell.stock(cytosol, "envelope_syne3_alpha", U)
nodes = cell.stock(cytosol, "cpx7673_available", U)
mobile = cell.stock(cytosol, "if_plectin_mobile", U)
on_actin = cell.stock(cytosol, "if_plectin_actin", U)
linked = cell.stock(cytosol, "if_plectin_cpx7673", U)
assembly = LincAssembly(sun=sun, syne=syne, nodes=nodes)
partition = PlectinPartition(
    polymer=filament, mobile=mobile, on_actin=on_actin, nodes=nodes, linked=linked,
)
parts: tuple[Component, ...] = (assembly, partition)
start: dict[Stock, Quantity] = {
    sun: 6 * U, syne: 6 * U, nodes: 0 * U, mobile: 1 * U, on_actin: 0 * U, linked: 0 * U,
}
