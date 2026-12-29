"""Compare TMEM68 transfer and CEPT1 demand at equal LPIN2 supply.

For the triolein comparison use dioleoyl DAG from the GPAT3–LPIN2
cohort alone. Shared ER TAG retains no chain labels, so follow the
published extent for this branch. Count one free CoA per new TAG.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa
from runs.contributions.l06_scd5 import oleoyl
from runs.contributions.l12_pigg import dag
from runs.contributions.l12_tmem68 import tag
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OleoylTransfer(Component):
    source = (
        "Q6ZPD8 RHEA:38219 PMID 15671038 human DGAT2 family acyl "
        "transfer. Assume compatible 1,2-DAG and rapid ER leaflet "
        "exchange. Transfer oleate from oleoyl-CoA directly, retaining "
        "the glycerol backbone. Borrow TMEM68 0.5/T unit-input scale "
        "for comparison only. Exclude monoalkylglycerol substrates."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    esterify = cycle(rate=activity * enzyme * donor * acceptor,
                     per_cycle=[move(1, acceptor, product), move(1, donor, released)], publish_extent=True)


active = cell.stock(cytosol, "er_active_dgat2l6", U)
route = OleoylTransfer(enzyme=active, donor=oleoyl, acceptor=dag, product=tag, released=coa)
supply = synthesis(active, 0 * U / T, source="Optional ER enzyme cohort.")
loss = degradation(active, 0.02 / T, source="Borrow TMEM68 assumed 50 T residence.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
