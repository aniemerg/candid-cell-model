"""A Golgi QSOX1 pulse changes which sialyltransferase can cap LacNAc.

O00391 RHEA:17357. PMC9841341 reports sialyltransferase redox
changes in mouse colon and direct ST6GAL1 oxidation in vitro. Use
one limiting disulfide per newly delivered enzyme as a conditional
activation step in a human epithelial context. Count only luminal
activity of the membrane form. Assume rapid oxygen exchange, retained
FAD, and no peroxide removal in this short window.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount,
    share,
)
from runs.contributions.l03_dystroglycan import cmp, golgi_stock
from runs.contributions.l06_st6galnac2 import donor
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l11_b4galt1 import processed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GolgiOxidation(Component):
    source = (
        "Use ERO1B 1/T oxidation scale at unit oxygen and enzyme. "
        "Human ST6GAL1 activity doi:10.1038/s41467-022-34029-7. "
        "Choose an eligible N-linked glycopeptide, match ST3GAL4 "
        "effective rate at unit donor and the existing 2 T exit time."
    )
    oxidase: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    dispatch = parameter(0.5 / T, nonnegative=True)
    activate = cycle(rate=oxidation * oxidase * precursor * oxygen,
                     per_cycle=[move(1, precursor, active), move(1, oxygen, peroxide)], publish_extent=True)
    cap = cycle(rate=transfer * active * site * donor,
                per_cycle=[move(1, site, capped), move(1, donor, released)], publish_extent=True)
    export = flow(source=capped, target=outside, rate=dispatch * capped)


oxidase = golgi_stock("active_qsox1")
precursor = golgi_stock("reduced_st6gal1")
active = golgi_stock("active_st6gal1")
peroxide = golgi_stock("hydrogen_peroxide")
capped = golgi_stock("glycopeptide_26_sialyl_lacnac")
outside = cell.stock(cytosol, "secreted_glycopeptide_26_sialyl_lacnac", U)
route = GolgiOxidation(oxidase=oxidase, precursor=precursor, active=active, oxygen=oxygen,
                       peroxide=peroxide, site=processed, capped=capped, donor=donor, released=cmp,
                       outside=outside)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    route,
    synthesis(oxidase, 0.05 * U / T, source="Assume steady insertion at 1 U."),
    synthesis(precursor, 0 * U / T, source="Optional reduced ST6GAL1 cohort."),
    *(degradation(s, 0.05 / T, source="Borrow Golgi 20 T lifetime from GALNT1.")
      for s in (oxidase, precursor, active)),
    SharedDraw(pool=precursor).named("cytosol_golgi_reduced_st6gal1_shared_draw"),
)
# Compare alpha2,3 vs alpha2,6 secretion with matched reduced ST6GAL1
# pulses and different QSOX1 availability. Include capped and outside
# in peptide and Neu5Ac totals, and active in the ST6GAL1 total.
start: dict[Stock, Quantity] = {
    oxidase: 1 * U, precursor: 0 * U, active: 0 * U, peroxide: 0 * U, capped: 0 * U, outside: 0 * U,
}
