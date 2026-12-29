"""Compare MYC output at fixed template and AGO2 with either input absent.
Only joint occupancy suppresses new initiation. Count message and HuR
in both bound forms and one AGO2 and guide per silenced complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_dicer import duplex
from runs.contributions.l05_ago2 import ago2
from runs.contributions.l05_mir93_locus import factor
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MycRepression(Component):
    source = (
        "PMID 19574298 human cell MYC repression requires HuR and let-7. "
        "Assume a competent let-7 duplex with rapid passenger disposal. "
        "One footprint per stable template and unit binding and release "
        "rates at 1 U. Keep HuR closed over this short pulse. Hepatocyte "
        "half-lives 44.156 and 46.396 h PMID 29449567 do not resolve "
        "cytosolic binding-state turnover."
    )
    hur: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    guide: Stock = reads_amount(U)
    ago: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    repressed: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * hur * message, per_cycle=[move(1, message, occupied), spend(1, hur)])
    unbind = cycle(rate=release * occupied, per_cycle=[move(1, occupied, message), form(1, hur)])
    load = cycle(rate=binding * guide * ago, per_cycle=[move(1, ago, loaded), spend(1, guide)])
    recruit = cycle(rate=binding * loaded * occupied,
                    per_cycle=[move(1, occupied, repressed), spend(1, loaded)], publish_extent=True)
    release_risc = cycle(rate=release * repressed,
                         per_cycle=[move(1, repressed, occupied), form(1, loaded)])


hur, message, occupied, loaded, repressed, busy, busy_hur = (
    cell.stock(cytosol, n, U) for n in (
        "available_elavl1", "myc_mrna", "myc_elavl1", "ago2_let7", "myc_elavl1_let7_ago2",
        "myc_ribosomes", "myc_elavl1_ribosomes",
    )
)
# Assume rapid import of translated MYC into the promoter-competent pool.
# Keep both template states equally translatable and allow run-off.
parts: tuple[Component, ...] = (
    MycRepression(hur=hur, message=message, occupied=occupied, guide=duplex, ago=ago2,
                  loaded=loaded, repressed=repressed),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=factor).named("myc_translation"),
    tr.Translation(message=occupied, free=tr.free, engaged=busy_hur, product=factor).named("hur_myc_translation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (hur, message, occupied, loaded, repressed, busy, busy_hur)}
