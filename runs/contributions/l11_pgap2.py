"""Q9UHJ9 RHEA:83851. l11_pgap3 owns PGAP2-dependent reacylation
and enzyme turnover. At equal PIGK delivery and PGAP3 activity vary
PGAP2 and compare soluble cargo, stable surface cargo and SCD5 extent.
Include both new protein states and released lipid in the respective
protein and sn-1 chain balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l11_copii import SurfaceDelivery
from runs.contributions.l11_pgap3 import lyso
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AnchorRelease(Component):
    source = (
        "PMID 16407401 mammalian cell lines support surface cleavage "
        "of lyso-GPI by phospholipase D activity. Leave enzyme identity "
        "unresolved. Track glycan-bearing soluble protein and residual "
        "mono-radyl phosphate separately, buffering water. Assume lyso "
        "cargo shares the 2 T transit of mature GPI, competing for Golgi "
        "lyso above two pools/T. Assume cleavage twice as fast as "
        "delivery at unit activity to represent unstable retention."
    )
    golgi: Stock = reads_amount(U)
    activity: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(golgi, capacity=ceiling * golgi, grant=proportional)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    release = cycle(rate=cleavage * activity * surface,
                    per_cycle=[move(1, surface, soluble), form(1, lipid)], publish_extent=True)


activity, surface, soluble, lipid = (
    cell.stock(cytosol, label, U) for label in
    ("surface_lyso_gpi_pld_activity", "surface_lyso_gpi_protein",
     "shed_gpi_glycoprotein", "surface_gpi_mono_radyl_glycerol_phosphate")
)
parts: tuple[Component, ...] = (
    SurfaceDelivery(arrived=lyso, exposed=surface).named("lyso_gpi_exit"),
    AnchorRelease(golgi=lyso, activity=activity, surface=surface, soluble=soluble, lipid=lipid),
    synthesis(activity, 0.05 * U / T, source="Assume stable unit cleavage capacity."),
    degradation(activity, 0.05 / T, source="Borrow PGAP2 machinery lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {activity: 1 * U, surface: 0 * U, soluble: 0 * U, lipid: 0 * U}
