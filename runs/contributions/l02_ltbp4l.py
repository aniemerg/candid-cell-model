"""O95967/Q8N2S1, PMC6789559. Follow the long, structural LTBP4
isoform. Fibulin-4 favors an extended conformation and tropoelastin
deposition. Select a matrix-accessible subset before extension.
Replace part of the existing LTBP4 scaffold pulse with this subset.
Do not consume latent TGF cargo or count a new LOXL1:FBLN5 site.

Compare restin binding, FBLN5 capture and tropoelastin retention at
fixed matrix input while varying EFEMP2 arrival from pro-LOX supply.
Count one LTBP4L and one effective EFEMP2 position in each extended
or deposited unit. Commit one precursor patch per deposition without
inferring molecular polymer size or chemical cross-link count.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_restin import free
from runs.contributions.l02_ltbp4 import cargo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LongLtbpRetention(Component):
    source = (
        "Assume extracellular association and extension share one "
        "1 T encounter at unit inputs. Use LTBP4:FBLN5 escape and "
        "deposition scales. Assume stable association after deposition."
    )
    long_form: Stock = reads_amount(U)
    fibulin: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    capture = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.5/T, nonnegative=True)
    deposition = parameter(1 / (U*T), nonnegative=True)
    extend = cycle(rate=capture * long_form * fibulin,
                   per_cycle=[move(1, long_form, extended), spend(1, fibulin)])
    release = cycle(rate=off * extended,
                    per_cycle=[move(1, extended, long_form), form(1, fibulin)])
    deposit = cycle(rate=deposition * extended * patch,
                    per_cycle=[move(1, extended, retained), spend(1, patch)], publish_extent=True)


compact, extended, retained = states = tuple(cell.stock(cytosol, name, U) for name in (
    "matrix_compact_ltbp4l", "matrix_efemp2_ltbp4l_extended", "matrix_efemp2_ltbp4l_eln",
))
parts: tuple[Component, ...] = (
    LongLtbpRetention(long_form=compact, fibulin=free, extended=extended, patch=cargo, retained=retained),
    Access(pool=extended).named("ltbp4l_deposition_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
