"""Q9Y2C2 IDA 769293–4. PMID 16192264, chondroitin substrate assays:
neighboring GalNAc sulfation influences acceptance. Track only prequalified
GlcA sites, one per tracer chain. Release may precede modification.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l02_gal3st1 import paps, pap
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChondroitinExit(Component):
    source = (
        "Borrow 1 T modification at unit inputs from l02_gal3st1 and "
        "0.5/T surface dispatch from l11_copii for both chain states. "
        "Allow concurrent transfer and exit up to twice the site pool/T. "
        "No selectivity in export, no secondary extracellular processing."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    plain_out: Stock = reads_amount(U)
    marked_out: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    dispatch = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(eligible, capacity=ceiling * eligible, grant=proportional)
    sulfate = cycle(rate=activity * active * donor * eligible,
                    per_cycle=[move(1, donor, spent), move(1, eligible, marked)],
                    publish_extent=True)
    bypass = flow(source=eligible, target=plain_out, rate=dispatch * eligible)
    export = flow(source=marked, target=marked_out, rate=dispatch * marked)


ust = golgi_stock("active_ust")
eligible = golgi_stock("chondroitin_ust_sites")
marked = golgi_stock("chondroitin_2s")
plain_out = cell.stock(cytosol, "secreted_chondroitin_no_2s", U)
marked_out = cell.stock(cytosol, "secreted_chondroitin_2s", U)
route = ChondroitinExit(active=ust, donor=paps, spent=pap, eligible=eligible,
                        marked=marked, plain_out=plain_out, marked_out=marked_out)
supply = synthesis(ust, 0.05 * U / T, source="Assume steady Golgi arrival at 1 U.")
loss = degradation(ust, 0.05 / T, source="Borrow Golgi B4GALT1 turnover of 0.05/T.")
parts: tuple[Component, ...] = (route, supply, loss)
# Optional eligible pulse shares donor with TPST2 and GAL3ST1.
start: dict[Stock, Quantity] = {
    ust: 1 * U, eligible: 0 * U, marked: 0 * U, plain_out: 0 * U, marked_out: 0 * U,
}
