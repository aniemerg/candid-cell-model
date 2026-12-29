"""Q16620, Reactome R-HSA-9026579. BDNF activates PLCG1 via
TrkB. Borrow one representative Y783 transfer from NTF3-stimulated
rat receptor data. Other marks are unresolved. Assume occupied
surface pairs in the existing closed neuronal pulse are primed and
expose one rapidly exchanging Y817 docking site per pair. Use the
FGFR1 encounter and release scales to estimate a 0.5 U docking
midpoint, neglect bound PLC residence and assume 1/T catalysis at
unit ATP with buffered pH. PLCG1 competes with FLT1 and FGFR1 and
feeds the same PIP2 cleavage route."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l05_bdnf_s6 import occupied
from runs.contributions.l12_flt1 import free, product, atp_c, adp_c


class TrkBTransfer(Component):
    source = __doc__
    receptor: Stock = reads_amount(U)
    plc: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    docking = parameter(0.5 * U, within=(0.001, 1000))
    transfer = parameter(1 / (U * T), nonnegative=True)
    phosphorylate = cycle(
        rate=transfer * receptor * atp * plc / (docking + plc),
        per_cycle=[move(1, plc, marked), move(1, atp, adp)],
        publish_extent=True,
    )



reaction = TrkBTransfer(
    receptor=occupied,
    plc=free,
    marked=product,
    atp=atp_c,
    adp=adp_c,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {

}
