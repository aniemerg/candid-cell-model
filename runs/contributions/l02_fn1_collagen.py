"""R-HSA-2327733. Mobile fibronectin partitions by collagen exposure.

PMID 3872795 supports masking of strong sites in native collagen.
Select intact I and newly exposed I and III gelatin, each with one
effective binding opportunity per trimer or fragment set. Do not
extrapolate a binding stoichiometry or an absolute affinity from
immobilized material. Retain occupied FN1 locally outside the mobile
TGM2 and washout pools. No covalent incorporation while held.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l02_mmp10 import unfolded
from runs.contributions.l02_mmp15 import gelatin
from runs.contributions.l10_tgm2 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GelatinVisibility(Component):
    source = "Allocate type III gelatin between MMP10 and FN1 at combined unit demand."
    available: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)


class FibronectinRetention(Component):
    source = (
        "Match gelatin association to MMP10 capture at 1 U free "
        "protein. Assume one tenth this access for intact collagen. "
        "Use 2 T residence as for FN washout. Require dissociation "
        "before processing by other consumers in this selected cohort."
    )
    mobile: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * mobile * matrix,
                 per_cycle=[move(1, matrix, complexed), spend(1, mobile)], publish_extent=True)
    release = cycle(rate=off * complexed, per_cycle=[move(1, complexed, matrix), form(1, mobile)])


parts: tuple[Component, ...] = (GelatinVisibility(available=unfolded),)
start: dict[Stock, Quantity] = {}
for label, matrix, exposure in (
    ("intact_i", collagen, 0.1),
    ("gelatin_i", gelatin, 1),
    ("gelatin_iii", unfolded, 1),
):
    held = cell.stock(cytosol, "matrix_fn1_held_" + label, U)
    start[held] = 0 * U
    parts += (FibronectinRetention(mobile=free, matrix=matrix, complexed=held,
                                   capture=exposure / (U * T)).named("fn1_capture_" + label),)
# At matched FN pulse compare TGM2 polymerization and washout with
# intact versus denatured I. Each complex counts in FN totals and
# once in its respective collagen lineage. No new alphaVbeta6 sites
# are counted until TGM2 acts.
