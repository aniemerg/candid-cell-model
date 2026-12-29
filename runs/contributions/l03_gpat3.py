"""Q53EU6 row 462093 (IDA). PMID 19318427 Fig 3B used oleoyl-CoA
and 1-oleoyl glycerol-3-phosphate in human HEK293 lysates. Isolate
that AGPAT activity. The separate GPAT assignment (462095) is not
assumed to supply its own acceptor. The reported apparent Vmax of
2 nmol/min/mg lysate cannot set a per-enzyme rate in this model.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa
from runs.contributions.l06_scd5 import oleoyl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OleoylLPAAcylation(Component):
    source = (
        "Q53EU6 GO:0003841. Use the shared cytosol-facing ER donor and "
        "assume an unsaturated encounter on the 1 T scale of sphingolipid "
        "acylation. Each new PA holds one incoming and one resident C18:1."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * active * donor * acceptor,
                     per_cycle=[spend(1, donor), spend(1, acceptor), form(1, product), form(1, released)],
                     publish_extent=True)


active = cell.stock(cytosol, "er_active_gpat3", U)
lpa = cell.stock(cytosol, "er_1_oleoyl_lpa", U)
pa = cell.stock(cytosol, "er_dioleoyl_pa", U)
acylation = OleoylLPAAcylation(active=active, donor=oleoyl, acceptor=lpa, product=pa, released=coa)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced ER insertion.")
loss = degradation(active, 0.05 / T, source="Borrow synthetic CERS lifetime of 20 T.")
parts: tuple[Component, ...] = (acylation, supply, loss)
# One unit of acceptor awaits the SCD5 stearoyl pulse.
start: dict[Stock, Quantity] = {active: 1 * U, lpa: 1 * U, pa: 0 * U}
