"""Q99447 GO:0004306. l12_sgpl1 already spends CTP on active
PCYT2 and releases pyrophosphate. Human cell labeling (PMC7397746)
supports CEPT1 contribution to diacyl PE including 34:1. Reuse its
existing active ER pool and DAG allocation. Apply its dilute choline
transfer coefficient of 1/(U² T) as a proxy pending matched donor data.

Each activation permits one transfer to DAG, releasing CMP. Pool rapid
ER leaflet exchange into delivery to the existing PIGG donor pool.
PIGG can return DAG. Count transfer extent separately from net PE
accumulation. No additional CTP or independent enzyme production."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l12_sgpl1 import cdp_ethanolamine
from runs.contributions.l12_cept1 import active
from runs.contributions.l03_slc25a36 import cmp_c
from runs.contributions.l12_pigg import dag, donor


class EthanolamineTransfer(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    pe: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    synthesize = cycle(
        rate=activity * enzyme * head * dag,
        per_cycle=[spend(1, head), spend(1, dag), form(1, cmp), form(1, pe)],
        publish_extent=True,
    )



reaction = EthanolamineTransfer(
    enzyme=active,
    head=cdp_ethanolamine,
    dag=dag,
    cmp=cmp_c,
    pe=donor,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {

}
