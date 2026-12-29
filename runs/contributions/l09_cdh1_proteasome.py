"""R-HSA-9766223, PMIDs 16980628 and 25086032. Limit the
proteasome branch to endosomal K48-tagged CDH1 after MDM2 release.
Treat extraction and dissociation as a black box. Intact CTNNB1
release is assumed, without transferring the Hakai branch Tyr mark.
Include three Ub equivalents in each extracted, occupied and retired
client. No second MDM2 release or extra ubiquitin charge.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_ank3 import beta
from runs.contributions.l09_cdh1_tag import tagged
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadherinExtraction(Component):
    source = (
        "Assume buffered membrane extraction machinery and two T "
        "residence matching MDM2 release. Return one mobile beta "
        "partner per released client for renewed capture by pro-CDH1."
    )
    pair: Stock = reads_amount(U)
    catenin: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    release = parameter(0.5 / T, nonnegative=True)
    extract = cycle(rate=release * pair,
                    per_cycle=[move(1, pair, client), form(1, catenin)], publish_extent=True)


client = cell.stock(cytosol, "extracted_k48_cdh1", U)
busy = cell.stock(cytosol, "proteasome_k48_cdh1", U)
products = cell.stock(cytosol, "k48_cdh1_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    CadherinExtraction(pair=tagged, catenin=beta, client=client),
    Delivery(extracted=client, available=free, occupied=busy).named("deliver_k48_cdh1"),
    Process(bound=busy, free=free, products=products).named("process_k48_cdh1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (client, busy, products)}
