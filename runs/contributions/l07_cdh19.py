"""SOX10 couples a conditional CDH19 promoter to shared ER entry.

R-HSA-9773192 and S0016508521034090. Borrow positive Cdh19 regulation
from mouse sacral neural crest. Select a responsive precursor context,
without co-inducing the melanocyte program. Borrow the free SOX10
state from MITF and assume the same exclusion of ERK-modified forms.
Use one effective contact per promoter. Assume rapid export and a
type I membrane precursor (F8VVI9 automatic annotation). Stop at
signal-cleaved ER chain equivalents without asserting surface delivery.

At 0.001 U sites drawn from residual transcription weight compare
0 and 0.5 U free SOX10. Follow template, shared SEC61-TRAP and
secretory cargo transit. Each engaged chain reserves one ribosome
and one channel. Both return on insertion. Each processed chain gives
one signal fragment. Assume stable ER products over this pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_sox10 import free as sox10
from runs.contributions.l06_cdh1_spc import CadherinSignalRemoval, active
from runs.contributions.l06_secretory import LuminalTransit, site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Cdh19Site(PromoterBinding):
    source = "R-HSA-9773192. Borrow AFP open fraction and 2 T mean residence."


class Cdh19Transcript(MNTTemplate):
    source = "S0016508521034090. Borrow one exported message per weighted completion."


class Cdh19Insertion(LuminalTransit):
    source = (
        "F8VVI9. Borrow 1/(U² T) capture and 1 T channel occupancy "
        "from l06_secretory. Assume integral membrane insertion with "
        "signal cleavage counted separately. Elongation work implicit."
    )


class Cdh19Processing(CadherinSignalRemoval):
    source = "Assume shared SPC recognition at CDH1 1/T and 1 U midpoint."


vacant = cell.stock(nucleus, "cdh19_vacant", U)
bound = cell.stock(nucleus, "cdh19_sox10", U)
message, inactive, busy, new, product, signal = (
    cell.stock(cytosol, "cdh19_" + key, U) for key in (
        "mrna", "inactive_mrna", "sec61_80s", "er_new", "er_cleaved", "er_signal",
    )
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (vacant, bound, message, inactive, busy, new, product, signal)
}
parts: tuple[Component, ...] = (
    Cdh19Site(free=sox10, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    Cdh19Transcript(productive=ac.productive, actb=tx.actb_available,
                    aldh2=tx.aldh2_available, available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("cdh19_decay"),
    Cdh19Insertion(template=message, channel=site, ribosome=tr.free, complex_=busy, lumen=new),
    Cdh19Processing(enzyme=active, chain=new, product=product, signal=signal),
)
