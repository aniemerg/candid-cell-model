"""Compare ER filling and TMCO1 flux across calcium pulses with
fixed SERCA2b and varying ARLN. Count one regulator and one pump
in occupied. Two Ca transferred per ATP, one ADP and Pi released.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_tmem64 import pump, calcium, stored, atp_c, adp_c, phosphate_c, transport
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AlnContact(SkaPairing):
    source = (
        "Q8WVX3 PMID 36523160. Treat only free monomer as available "
        "and assume exclusive occupancy with other pump regulators. "
        "Borrow pTUNAR association 1/(U T), escape 1/T."
    )


class ShiftedPump(Component):
    source = (
        "PMC5696797 mouse SERCA2b with ALN in COS-7 homogenates, "
        "lower apparent calcium affinity. Test a 1.5-fold increase "
        "in calcium midpoint on human pump at fixed maximal activity. "
        "Magnitude assumed. Retain l11_tmem64 Hill approximation "
        "and coupling. Protons and water buffered."
    )
    bound: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    shift = parameter(1.5, within=(0.01, 10))
    _half = shift * transport.half
    uptake = cycle(rate=transport.turnover * bound * atp * ca * ca / (_half * _half + ca * ca),
                   per_cycle=[move(2, ca, lumen), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)


free = cell.stock(cytosol, "er_arln_monomer", U)
occupied = cell.stock(cytosol, "arln_serca2b", U)
parts: tuple[Component, ...] = (
    AlnContact(first=free, second=pump, pair=occupied, off=1 / T),
    ShiftedPump(bound=occupied, ca=calcium, lumen=stored, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=free).named("arln_access"),
    synthesis(free, 0 * U / T, source="Optional ER ARLN monomer delivery."),
    degradation(free, 0.02 / T, source="Borrow pTUNAR free lifetime of 50 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, occupied: 0 * U}
