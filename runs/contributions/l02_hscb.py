"""Q8IWL3, PMID 26749241. Select matrix HSCB (HSC20) with HSPA9
at SDHAF1-bound SDHB. The transferable 2Fe2S pool represents
donation from holo-ISCU. No soluble cytoplasmic HSCB transport.
For a resolved comparison disable l06_samd4a RelayMaturation.loading
and use its unchanged imported apo and two-cluster complement.

Compare NDUFS7 loading and succinate oxidation across SDHAF1 pulses.
Docked and engaged each retain SDHB and SDHAF1, engaged also holds
one HSCB and HSPA9. A completed relay receives nine iron and ten
sulfide equivalents. No assignment of individual delivery order.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_ndufs8 import hscb, motor, small, atp_m, adp_m, phosphate
from runs.contributions.l06_samd4a import apo, factor, complement, sdhb
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class RelayHandoff(Component):
    source = (
        "Assume unit encounters and one HSPA9 ATP per concerted "
        "handoff as for NDUFS7. Reversible docking with a 2 T mean "
        "escape prevents permanent trapping when donor sets are absent. "
        "Hold donor scaffold recycling implicit as for l01_niaufx."
    )
    client: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    recruit = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(1 / (U * U * U * T), nonnegative=True)
    dock = cycle(rate=capture * client * adaptor,
                 per_cycle=[move(1, client, docked), spend(1, adaptor)])
    detach = cycle(rate=escape * docked, per_cycle=[move(1, docked, client), form(1, adaptor)])
    bind = cycle(rate=recruit * docked * helper * motor,
                 per_cycle=[move(1, docked, engaged), spend(1, helper), spend(1, motor)])
    abort = cycle(rate=escape * engaged,
                  per_cycle=[move(1, engaged, docked), form(1, helper), form(1, motor)])
    deliver = cycle(rate=delivery * engaged * cluster * complement * atp,
                    per_cycle=[move(1, engaged, product), spend(1, cluster), spend(1, complement),
                               form(1, helper), form(1, motor), form(1, adaptor),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


docked = cell.stock(matrix, "sdhaf1_apo_sdhb", U)
engaged = cell.stock(matrix, "hscb_hspa9_sdhaf1_sdhb", U)
parts: tuple[Component, ...] = (
    RelayHandoff(client=apo, adaptor=factor, helper=hscb, motor=motor,
                 docked=docked, engaged=engaged, cluster=small, complement=complement,
                 product=sdhb, atp=atp_m, adp=adp_m, pi=phosphate),
    *(Access(pool=stock).named("sdhb_access_" + label) for label, stock in (
        ("apo", apo), ("sdhaf1", factor), ("donors", complement),
        ("docked", docked), ("engaged", engaged),
    )),
)
start: dict[Stock, Quantity] = {docked: 0 * U, engaged: 0 * U}
