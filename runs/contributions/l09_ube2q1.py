"""Q7Z7E8. Rehman et al. doi:10.1126/sciadv.adh0123 report
E3-independent modification of the long B4GALT1 cytoplasmic domain
in peptide assays. Test access on a conditional long-form cohort,
counting the first serine ester only. No change to short-form Golgi
enzyme activity inferred. Follow UBA1 competition with UBE2Q2 as
Q1 becomes available again. Retain Ub on the tail over this pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_per2 import E2Exchange
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import enzyme, loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TailEster(Component):
    source = (
        "Assume exposed cytosolic serine, no E3 and a dilute transfer "
        "coefficient half the borrowed UBA1 charging scale to allow "
        "for restricted access to a tethered acceptor."
    )
    loaded: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    attach = cycle(rate=transfer * loaded * tail,
                   per_cycle=[move(1, loaded, idle), move(1, tail, ester)], publish_extent=True)


idle = cell.stock(cytosol, "active_ube2q1", U)
charged = cell.stock(cytosol, "ube2q1_ub_thioester", U)
tail = cell.stock(cytosol, "long_b4galt1_tail", U)
ester = cell.stock(cytosol, "long_b4galt1_tail_ub_ester", U)
parts: tuple[Component, ...] = (
    E2Exchange(donor=loaded, acceptor=idle, released=enzyme, loaded=charged).named("charge_ube2q1"),
    TailEster(loaded=charged, idle=idle, tail=tail, ester=ester),
    Access(pool=idle).named("ube2q1_access"),
    synthesis(idle, 0 * U / T, source="Optional enzyme pulse with exposed tail cohort."),
    degradation(idle, 0.1 / T, source="Borrow UBE2Q2 10 T idle lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (idle, charged, tail, ester)}
