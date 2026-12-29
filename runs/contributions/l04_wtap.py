"""Q15007, doi:10.1038/s41422-022-00741-8 reports 2:1 WTAP to
VIRMA in resolved human density. doi:10.1038/s41422-022-00725-8
supports WTAP-mediated association with METTL3. Assume one preformed
METTL3:METTL14 per scaffold and other recruitment factors buffered.
Represent an optional pool of subunits available for targeted assembly.
Only the assembled population accesses the l04_wmm cohort. Do not
infer that free catalytic dimers lack intrinsic methyltransferase activity.

Compare zero and 2 U extra WTAP at unit VIRMA and catalytic pair for
marked versus unmarked RNA entering CPSF processing. Count two WTAP
and one VIRMA in scaffold and completed WMM including basal supply,
with assembled loss retained. Short pulse without subunit exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_wmm import wmm
from runs.nuclear_inventory import cell, nucleus


class WriterAssembly(Component):
    source = "Assume 1 T assembly per step at 2 U WTAP and 1 U other partners."
    wtap: Stock = reads_amount(U)
    virma: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    association = parameter(0.25 / (U * U * T), nonnegative=True)
    completion = parameter(1 / (U * T), nonnegative=True)
    organize = cycle(rate=association * wtap * wtap * virma,
                     per_cycle=[spend(2, wtap), spend(1, virma), form(1, scaffold)])
    assemble = cycle(rate=completion * scaffold * catalytic,
                     per_cycle=[spend(1, scaffold), spend(1, catalytic), form(1, active)],
                     publish_extent=True)


wtap, virma, scaffold, catalytic = (
    cell.stock(nucleus, name, U) for name in
    ("available_wtap", "available_virma", "wtap_dimer_virma", "mettl3_mettl14_pair")
)
parts: tuple[Component, ...] = (
    WriterAssembly(wtap=wtap, virma=virma, scaffold=scaffold, catalytic=catalytic, active=wmm),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (wtap, virma, scaffold, catalytic)}
