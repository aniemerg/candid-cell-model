"""Q13882 PTK6. A short epithelial adhesion pulse ending at CRK docking.

PMID 15572663 identifies Y31 and Y118 as PTK6 targets in cultured cells.
Track both modifications in arbitrary order as a single and then double
mark. Model only high-occupancy CRKII recruitment to doubly marked PXN,
using one effective CRK set as in l02_cas. Restrict the pulse to mobile
PXN, with IPP contacts drawing from the same starting pool. Count both
bound and free doubly marked PXN in the phosphate balance.

PMID 12121988 studied recombinant Brk with synthetic peptide substrates.
UniProt reports ATP Km 83 micromolar and Vmax 37 nmol/min/mg enzyme.
Neither is calibrated to intact PXN or the model's U and T scales.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_parva_pxn import pxn
from runs.contributions.l02_cas import crk
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PaxillinPhosphorylation(Component):
    source = (
        "Use the l01_dab1 1 T unit-input phosphorylation and capture "
        "scales and 2 T CRK residence. Assume two equivalent available "
        "sites before the first transfer. Omit phosphatase recovery."
    )
    kinase: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    first = cycle(
        rate=2 * activity * kinase * mobile * atp,
        per_cycle=[move(1, mobile, single), move(1, atp, adp)],
    )
    second = cycle(
        rate=activity * kinase * single * atp,
        per_cycle=[move(1, single, double), move(1, atp, adp)],
    )
    recruit = cycle(
        rate=capture * adaptor * double,
        per_cycle=[spend(1, adaptor), move(1, double, complexed)],
        publish_extent=True,
    )
    release = cycle(
        rate=off * complexed,
        per_cycle=[form(1, adaptor), move(1, complexed, double)],
    )


active = cell.stock(cytosol, "adhesion_active_ptk6", U)
single = cell.stock(cytosol, "adhesion_pxn_1p", U)
double = cell.stock(cytosol, "adhesion_pxn_2p", U)
bound = cell.stock(cytosol, "adhesion_pxn_2p_crk", U)
reaction = PaxillinPhosphorylation(
    kinase=active, mobile=pxn, single=single, double=double, adaptor=crk,
    complexed=bound, atp=atp_c, adp=adp_c,
)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Optional pulse of adhesion-localized active PTK6."),
    degradation(active, 0.05 / T, source="Borrow l01_dab1 kinase lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, single, double, bound)}
