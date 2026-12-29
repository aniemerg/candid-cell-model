"""PMID 34818527. Interphase envelope repair only. Compare double
cable contacts and proteasome occupancy with different BROX recruitment.
Select one SYNE2G equivalent per site. Return lamina-bound SUN2, intact
FHOD1 bundle and adjacent polymer on commitment. Count tagged, busy
and processed equivalents in the SYNE2 balance. No force calculation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_sun2 import anchored
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l12_syne2 import second, bundled, filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CableRelease(Component):
    source = (
        "Use local BROX-associated tagging machinery as the effective "
        "catalyst without assigning intrinsic E3 activity to BROX. "
        "Assume 1 T unit transfer and extraction with one precharged "
        "package as in SPOP. Choose proteasomal disposal and targeting "
        "of doubly engaged sites as replaceable assumptions."
    )
    machinery: Stock = reads_amount(U)
    cable: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    sun: Stock = reads_amount(U)
    bundle: Stock = reads_amount(U)
    neighbor: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    release = cycle(rate=activity * machinery * cable * donor,
                    per_cycle=[move(1, cable, tagged), spend(1, donor), form(1, sun),
                               form(1, bundle), form(1, neighbor)], publish_extent=True)


machinery, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in
    ("envelope_brox_tagging_sets", "tagged_syne2g", "proteasome_syne2g", "syne2g_peptides")
)
parts: tuple[Component, ...] = (
    Access(pool=second).named("syne2g_double_access"),
    CableRelease(machinery=machinery, cable=second, donor=donor, tagged=tagged,
                 sun=anchored, bundle=bundled, neighbor=filament),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_syne2g"),
    Process(bound=busy, free=free, products=products).named("process_syne2g"),
    synthesis(machinery, 0 * U / T, source="Optional envelope repair recruitment."),
    degradation(machinery, 0.1 / T, source="Assume effective residence of ten unit transfers."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (machinery, tagged, busy, products)}
