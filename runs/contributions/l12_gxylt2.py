"""Two successive xylose transfers on pre-existing O-glucose sites.

R03 A0PJZ3 2702-3 (IEA, RHEA:56064). PMID 22117070 supports ordered
first and second transfer by different human enzymes on Notch EGF repeats.
Follow one qualifying site per client and omit the GXYLT1 alternative.
Treat the existing Golgi donor and UDP pools as rapidly exchangeable
secretory-pathway equivalents. Competition with dystroglycan depends
on this approximation. No physical colocalization is inferred.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l03_dystroglycan import xylose, udp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlucoseExtension(Component):
    source = (
        "EC 2.4.2.42 and PMID 22117070. Assume unsaturated acceptors and "
        "donor with equal synthetic rates to isolate substrate competition. "
        "At unit amounts each transfer requests one U/T, with total access "
        "capped at two donor turnovers per T across the three requests."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(donor, capacity=ceiling * donor, grant=proportional)
    initiation = parameter(1 / (U * U * T), nonnegative=True)
    extension = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(
        rate=initiation * first * glucose * donor,
        per_cycle=[spend(1, glucose), spend(1, donor), form(1, single), form(1, released)],
        publish_extent=True,
    )
    finish = cycle(
        rate=extension * second * single * donor,
        per_cycle=[spend(1, single), spend(1, donor), form(1, double), form(1, released)],
        publish_extent=True,
    )


gxylt2 = cell.stock(cytosol, "luminal_active_gxylt2", U)
xxylt1 = cell.stock(cytosol, "luminal_active_xxylt1", U)
glucose = cell.stock(cytosol, "egf_o_glucose", U)
single = cell.stock(cytosol, "egf_xyl_glucose", U)
double = cell.stock(cytosol, "egf_xyl_xyl_glucose", U)
processing = GlucoseExtension(
    first=gxylt2, second=xxylt1, glucose=glucose, single=single,
    double=double, donor=xylose, released=udp,
)
parts: tuple[Component, ...] = (processing,) + tuple(
    rule for protein in (gxylt2, xxylt1) for rule in (
        synthesis(protein, 0.05 * U / T, source="Balance assumed 1 U of mature transferase."),
        degradation(protein, 0.05 / T, source="Assume 20 T lifetime as for dystroglycan processing."),
    )
)
# Supply glucose for an added cohort. Transferred xylose = single + 2 * double.
start: dict[Stock, Quantity] = {
    gxylt2: 1 * U, xxylt1: 1 * U, glucose: 0 * U, single: 0 * U, double: 0 * U,
}
