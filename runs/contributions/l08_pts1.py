"""Reactome R-HSA-9033233. Human ACOT4 is a PTS1 cargo (PMC4359377,
human reference set). Imported ACOT4 replenishes the succinyl-CoA
thioesterase that supplies CoA for ACAA1 (PMID 16940157).

Use an isoform-unspecified PEX5 cohort apart from PTS2-dedicated
PEX5L. Both deliveries use PEX13/14 docking and PEX2/10/12 sites,
cytosolic UBE2D recruitment and the PEX26-dependent retrieval motor.
Count one PEX5 and one cargo per complex. Track mature activity
in subunit equivalents and assume no cytosolic ACOT4 activity.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_acot4 import acot4
from runs.contributions.l08_pex5 import available, occupied, pex5
from runs.contributions.l08_pex5l_tag import PeroxisomalUbiquitination, e2
from runs.contributions.l09_fem1a import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class AcotImport(Component):
    source = (
        "Borrow 1 T unit-input capture, docking and delivery from ACAA1. "
        "Assume both cargo classes together access at most twice the free "
        "docking site amount per T. No ATP debit before receptor recycling."
    )
    precursor: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    access = parameter(2 / T, nonnegative=True)
    allocation = share(vacant, capacity=access * vacant, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * receptor * precursor,
                 per_cycle=[move(1, precursor, loaded), spend(1, receptor)], publish_extent=True)
    dock = cycle(rate=docking * loaded * vacant,
                 per_cycle=[move(1, loaded, docked), spend(1, vacant)], publish_extent=True)
    deliver = cycle(rate=transit * docked,
                    per_cycle=[move(1, docked, retained), form(1, mature)], publish_extent=True)


precursor, loaded, docked, retained, bound = (
    cell.stock(cytosol, name, U) for name in
    ("acot4_precursor", "pex5_acot4", "pex5_acot4_on_site", "pex5_on_site", "ub_ube2d_pex5_on_site")
)
route = AcotImport(precursor=precursor, receptor=pex5, loaded=loaded, vacant=available,
                   docked=docked, retained=retained, mature=acot4)
tag = PeroxisomalUbiquitination(occupied=retained, e2=e2, package=donor, complexed=bound,
                                tagged=occupied).named("pts1_receptor_tag")
supply = synthesis(precursor, 0.05 * U / T, source="Move prior mature ACOT4 supply to its precursor.")
parts: tuple[Component, ...] = (route, tag, supply)
start: dict[Stock, Quantity] = {
    precursor: 0 * U, loaded: 0 * U, docked: 0 * U, retained: 0 * U, bound: 0 * U,
}
