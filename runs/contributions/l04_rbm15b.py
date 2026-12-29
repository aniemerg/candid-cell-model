"""doi:10.1038/nature19342. Human RNA binding and methylation data
support RBM15B targeting of writer to cellular messages. Assume the
same illustrative accessible site as l04_wmm. Resolve one recruited
path in competition with basal marking and CPSF, without claiming
specificity for minor introns. Compare matched SAM and joined RNA
with and without mobile RBM15B for CPSF input and SAH. Count engaged
RNA with unmarked material and both proteins until methyl transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_wmm as writer
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class WriterRecruitment(Component):
    source = (
        "Assume 1 T recruitment at unit protein inputs followed by "
        "1 T methyl transfer at unit SAM. No other tail changes."
    )
    factor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=capture * factor * enzyme * joined,
                    per_cycle=[move(1, joined, held), spend(1, factor), spend(1, enzyme)])
    mark = cycle(rate=activity * held * sam,
                 per_cycle=[move(1, held, marked), move(1, sam, sah), form(1, enzyme), form(1, factor)],
                 publish_extent=True)


factor = cell.stock(nucleus, "mobile_rbm15b", U)
held = cell.stock(nucleus, "rbm15b_wmm_minor_joined", U)
parts: tuple[Component, ...] = (
    Access(pool=writer.wmm).named("wmm_access"),
    WriterRecruitment(factor=factor, enzyme=writer.wmm, joined=writer.minor.joined,
                      held=held, marked=writer.tagged, sam=writer.sam, sah=writer.sah),
)
start: dict[Stock, Quantity] = {factor: 0 * U, held: 0 * U}
