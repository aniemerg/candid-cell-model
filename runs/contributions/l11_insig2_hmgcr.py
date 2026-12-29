"""At equal CH25H and SCAP supply compare ER reductase tagging,
mevalonate and SREBP delivery. One occupied unit holds one HMGCR,
INSIG2 and 25HC. Both escape and tagging recover site and ligand.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_insig2 import available
from runs.contributions.l06_ch25h import ligand, OxysterolCapture
from runs.contributions.l09_tmub1 import hmgcr, ligase, donor, tagged
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SelectReductase(OxysterolCapture):
    source = (
        "Q9Y5U4 doi:10.1038/s41467-019-14231-w Insig-2 dependent "
        "HMGCR degradation in cultured cells. Test one ligand per "
        "occupied reductase by analogy with human SCAP PMID 33446483. "
        "Borrow l06_ch25h capture 1.8/(U² T) and escape 0.2/T. "
        "Bound enzyme unavailable for mevalonate synthesis."
    )


class TransferTag(Component):
    source = (
        "Assume the same ERLIN-TMUB1-gp78 activity as INSIG1 "
        "PMID 21343306 with one donor package per client, 1/(U² T). "
        "Commit to existing VCP extraction. No extra basal turnover."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    tag = cycle(rate=activity * enzyme * substrate * donor,
                per_cycle=[move(1, substrate, product), spend(1, donor), form(1, site),
                           form(1, ligand)], publish_extent=True)


held = cell.stock(cytosol, "insig2_25hc_hmgcr", U)
parts: tuple[Component, ...] = (
    SelectReductase(ligand=ligand, available=available, mobile=hmgcr, held=held),
    TransferTag(enzyme=ligase, substrate=held, donor=donor, product=tagged,
                site=available, ligand=ligand),
    Access(pool=held).named("insig2_hmgcr_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
