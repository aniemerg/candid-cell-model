"""Human-GEM MAR06371. Select SLC36A2 in proximal S1.
doi:10.1172/JCI36625 human kidney localization and wild-type
oocyte transport give glycine Km 0.49 mM and proline Km 0.14 mM.
Use 0.1 mM/U at the apical face, one H per neutral amino acid.
For this pulse identify the shared exterior with filtrate and
omit other tissue cohorts. Assume sustained inward drive.

Compare GART substrate and EPRS1 charging under a mixed pulse.
Each uptake removes one proton and one amino acid from the bath
and delivers both to the cytosol. Count amino acids separately.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_grin1 import glycine as outside
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l06_pat1 import free
from runs.contributions.l08_prot import bath
from runs.contributions.l10_mct1 import h_in, h_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProximalRecovery(Component):
    source = (
        "Assume mutually exclusive substrate occupancy with equal "
        "maximal turnover 1/T borrowed from PAT1 and independent "
        "proton permission at the initial 1 U bath amount."
    )
    carrier: Stock = reads_amount(U)
    go: Stock = reads_amount(U)
    gi: Stock = reads_amount(U)
    po: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _gly = go / (4.9 * U)
    _pro = po / (1.4 * U)
    _rate = turnover * carrier * ho / (1 * U + ho) / (1 + _gly + _pro)
    take_gly = cycle(rate=_rate * _gly, per_cycle=[move(1, go, gi), move(1, ho, hi)], publish_extent=True)
    take_pro = cycle(rate=_rate * _pro, per_cycle=[move(1, po, pi), move(1, ho, hi)], publish_extent=True)


active = cell.stock(cytosol, "apical_slc36a2", U)
route = ProximalRecovery(carrier=active, go=outside, gi=glycine, po=bath, pi=free, ho=h_out, hi=h_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional S1 surface delivery."),
    degradation(active, 0.05 / T, source="Borrow PAT1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
