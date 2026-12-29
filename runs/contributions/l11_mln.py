"""Optional human duodenal M-cell pulse of mature motilin.

For a positive pulse, cumulative packaging divided by input gives the
fraction ever export-ready. Packaged stock alone excludes secreted cargo.
Unready + packaged + secreted is constant. Empty slots + packaged is
constant with immediate return of capacity after exocytosis.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_exocyst import ready, cis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MotilinRelease(Component):
    source = (
        "P12872 row 167948 TAS. PMID 2914635 human duodenal extracts "
        "include multiple molecular forms. Count only mature hormone as "
        "in human M-cell organoid secretion measurements (PMID 34662713). "
        "Model granule priming under sustained secretory drive. A slot is "
        "one U capacity, not a single vesicle. Assume sharing of the "
        "existing surface SNARE sets. Borrow 2/(U T) fusion from "
        "l11_exocyst, matching priming at 0.25 U SNARE and 0.5 U slots."
    )
    cargo: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    packaged: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    priming = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(2 / (U * T), nonnegative=True)
    package = cycle(
        rate=priming * cargo * slots,
        per_cycle=[move(1, cargo, packaged), spend(1, slots)], publish_extent=True,
    )
    secrete = cycle(
        rate=pairing * packaged * ready,
        per_cycle=[move(1, packaged, released), form(1, slots), move(1, ready, cis)],
        publish_extent=True,
    )


mature = cell.stock(cytosol, "mature_motilin", U)
slots = cell.stock(cytosol, "motilin_priming_capacity", U)
packaged = cell.stock(cytosol, "export_ready_motilin", U)
released = cell.stock(cytosol, "secreted_motilin", U)
release = MotilinRelease(
    cargo=mature, slots=slots, packaged=packaged, released=released, ready=ready, cis=cis,
)
parts: tuple[Component, ...] = (release,)
start: dict[Stock, Quantity] = {mature: 0 * U, slots: 0.5 * U, packaged: 0 * U, released: 0 * U}
