"""Human-GEM MAR06540 and RHEA:27671. SCP2 delivers surface PI.

Consider minor direct PI cleavage competing with PI4KA before ring
phosphorylation. DAG joins the existing surface pool. Distinguish the
1D-1-phosphate head from ISYNA1's 1D-3-phosphate and BPNT1's 4-phosphate.
Hydrolysis returns one phosphate and one ring to CDIPT or MIOX. Retain
the existing PLCD1 and IMPA1 supplies. Assume dilute substrate channels,
rapid resolution of cyclic intermediates and buffered water.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l05_bdkrb2 import dag
from runs.contributions.l05_impa1 import impa1, inositol
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_plcd1 import active
from runs.contributions.l11_scp2 import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RingReturn(Component):
    source = (
        "PLCD1 P51178 GO:0120548 PMID 7890667. Assume PI cleavage at 5% "
        "of l10_plcd1 PIP2 activity with the same 1 U calcium midpoint. "
        "IUPHAR 1464 supports IMPA1 on 1-P. Borrow l05_impa1 rate on 4-P."
    )
    plc: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    direct = parameter(0.05 / (U * T), nonnegative=True)
    recovery = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=direct * plc * lipid * ca / (1 * U + ca),
                per_cycle=[spend(1, lipid), form(1, backbone), form(1, head)],
                publish_extent=True)
    release = cycle(rate=recovery * phosphatase * head,
                    per_cycle=[spend(1, head), form(1, ring), form(1, pi)],
                    publish_extent=True)


mono = cell.stock(cytosol, "d_myo_inositol_1_phosphate", U)
route = RingReturn(plc=active, phosphatase=impa1, ca=calcium, lipid=surface,
                   backbone=dag, head=mono, ring=inositol, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {mono: 0 * U}
