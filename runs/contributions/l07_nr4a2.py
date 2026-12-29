"""Conditional NR4A2-dependent SLC6A3 output in a neuronal context.

P43354 GO:0000981 and GO:0071542. PMID 10640687 reports increased
activity of several human DAT promoter constructs with Nurr1. Model
effective occupancy of a permissive locus, without concluding direct
binding at a particular element or activation in unrelated cell types.

Supply active NR4A2 only for this context. At full occupancy allocate
0.001 U of the shared 1 U other-gene weight as for the AFP cohort.
Reserve the same share when CLOCK is present by limiting the latter's
allocation in l07_clock. Count newly completed RNA before degradation.
No transporter synthesis or activity is inferred from this output.
"""

from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_mnt, l04_nkx28, transcription as tx
from runs.nuclear_inventory import cell, nucleus


class NurrBinding(l04_nkx28.PromoterBinding):
    source = "P43354. Assume open-fraction gating and 2 T mean residence as for NKX2.8."


class DatOutput(l04_mnt.MNTTemplate):
    source = "PMID 10640687. Track the occupancy-responsive component of SLC6A3."


nr4a2 = cell.stock(nucleus, "available_nr4a2", U)
vacant = cell.stock(nucleus, "slc6a3_vacant", U)
bound = cell.stock(nucleus, "slc6a3_nr4a2", U)
message = cell.stock(nucleus, "slc6a3_induced_rna", U)
start: dict[Stock, Quantity] = {nr4a2: 0 * U, vacant: 0.001 * U, bound: 0 * U, message: 0 * U}
binding = NurrBinding(free=nr4a2, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed)
output = DatOutput(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=bound, message=message,
)
parts: tuple[Component, ...] = (binding, output)
