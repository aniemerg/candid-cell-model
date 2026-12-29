"""RAP1A-GTP holds BRAF on endosomes, where it activates MEK1 and MEK2.

With RAP1A loaded through the CRK and RAPGEF1 route vary BRAF and
compare active MEK1 and MEK2, ERK delivery downstream of them, BRAF
left for KSR and RIT1, and RAP1A-GTP left for KRIT1 and RADIL. Each
complex holds one RAP1A-GTP and one BRAF. Each activation moves one
MEK and uses two ATP with the kinase retained. Silent without
RAP1A-GTP or BRAF. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_mek2_ubtf import mek2
from runs.contributions.l05_rap1a import active as rap_gtp
from runs.contributions.l07_ksr1_mek2 import free as resting_mek2
from runs.contributions.l11_ksr1 import adp_c, atp_c, braf, mek1, substrate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RapBrafRelay(Component):
    source = (
        "R-HSA-9610152 P62834 with P15056, P36507 and Q02750. "
        "PMID 9560161 Rap1 mediates sustained MAP kinase activation "
        "by nerve growth factor through B-Raf in PC12 cells. Wu, Lai "
        "and Mobley 2001 Neuron 32:801 NGF drives persistent Rap1 "
        "signaling from endosomes. PMID 27503831 and PMID 16939974 "
        "event references. Follow the RIT1 relay of l05_rit1, one "
        "BRAF per membrane RAP1A-GTP at 1/(U T) with 1/T release and a "
        "dilute dual-phosphate transfer of 1/(U² T) to either MEK, "
        "borrowed. The RAP1A pool is not resolved by membrane, so the "
        "endosomal site is a label for this complex only. Bound "
        "RAP1A is not hydrolysed. GAPs act after release. ERK docking "
        "on the complex is not followed, active MEK feeds the "
        "existing ERK routes."
    )
    on: Stock = reads_amount(U)
    braf: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    free_one: Stock = reads_amount(U)
    marked_one: Stock = reads_amount(U)
    free_two: Stock = reads_amount(U)
    marked_two: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * on * braf, per_cycle=[move(1, on, bound), spend(1, braf)])
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, on), form(1, braf)])
    transmit_one = cycle(rate=transfer * bound * free_one * atp,
                         per_cycle=[move(1, free_one, marked_one), move(2, atp, adp)],
                         publish_extent=True)
    transmit_two = cycle(rate=transfer * bound * free_two * atp,
                         per_cycle=[move(1, free_two, marked_two), move(2, atp, adp)],
                         publish_extent=True)


bound = cell.stock(cytosol, "endosomal_rap1a_gtp_braf", U)
parts: tuple[Component, ...] = (
    RapBrafRelay(on=rap_gtp, braf=braf, bound=bound, free_one=substrate, marked_one=mek1,
                 free_two=resting_mek2, marked_two=mek2, atp=atp_c,
                 adp=adp_c).named("l11b_rap1a_braf_relay"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
