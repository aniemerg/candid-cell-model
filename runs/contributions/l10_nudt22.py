"""Q9BRQ3 RHEA:29555. Two substrates for one cytosolic NUDT22 pool.

PMID 29413322 per UniProt: UDP-glucose Km 16.5 µM and kcat 0.69/s,
UDP-galactose Km 51.4 µM and kcat 0.55/s. Assume 100 µM/U as for
other nucleotide salvage, giving 0.165 and 0.514 U. Each hydrolysis
returns one UMP to CMPK1 and one hexose phosphate. Galactose 1-P
can re-enter GALT, glucose 1-P can reach PGM1. This route competes
with glycogen extension and the UDP-sugar epimerase.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_dolichol import ump
from runs.contributions.l03_gale import galactose
from runs.contributions.l03_galt import gal1p
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l10_glycogen import udp_glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UdpSugarPartition(Component):
    source = (
        "Assume mutually exclusive binding and saturating metal. "
        "Set UDP-glucose maximum to 1/T as for NUDT14 and preserve "
        "the measured turnover ratio. Water and protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    galactose: Stock = reads_amount(U)
    glc1: Stock = reads_amount(U)
    gal1: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _g = glucose / (0.165 * U)
    _a = galactose / (0.514 * U)
    _capacity = turnover * enzyme / (1 + _g + _a)
    hydrolyze_glc = cycle(
        rate=_capacity * _g,
        per_cycle=[move(1, glucose, glc1), form(1, nucleotide)], publish_extent=True,
    )
    hydrolyze_gal = cycle(
        rate=_capacity * (0.55 / 0.69) * _a,
        per_cycle=[move(1, galactose, gal1), form(1, nucleotide)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_nudt22", U)
route = UdpSugarPartition(
    enzyme=active, glucose=udp_glucose, galactose=galactose, glc1=g1p, gal1=gal1p, nucleotide=ump,
)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume steady supply at 1 U."),
    degradation(active, 0.05 / T, source="Borrow UCK1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
