"""At equal deoxycytidine pulse compare dCMP delivery to DCTD
and CMPK1 with and without free UTP. Count one dCMP per nucleotide
donor spent, preserving adenylates and uridylates separately.
Matrix TK2 and the reserved glycan UTP pool remain distinct.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dctd import dcmp
from runs.contributions.l02_glycan import udp
from runs.contributions.l06_tpk1 import utp
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DeoxycytidineRecovery(Component):
    source = (
        "Human-GEM MAR04513 P27707 RHEA:46041. Human DCK PMID "
        "7488121, ATP provides 3-10% at equimolar ATP and UTP. "
        "Choose ATP weight 0.07 for a 6.5% split at equal amounts. "
        "UTP Km 1 micromolar at assumed 100 micromolar/U. Approximate "
        "ATP competition without its negative cooperativity. Assume "
        "1 U dCyd half scale, 1/T turnover, buffered Mg and H+."
    )
    enzyme: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    utp: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    weight = parameter(0.07, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme * nucleoside / (1 * U + nucleoside)
    _rate = _capacity / (0.01 * U + utp + weight * atp)
    adenine = cycle(
        rate=_rate * weight * atp,
        per_cycle=[move(1, nucleoside, product), move(1, atp, adp)], publish_extent=True,
    )
    uracil = cycle(
        rate=_rate * utp,
        per_cycle=[move(1, nucleoside, product), move(1, utp, udp)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_dck", U)
dc = cell.stock(cytosol, "deoxycytidine", U)
route = DeoxycytidineRecovery(enzyme=active, nucleoside=dc, product=dcmp,
                              atp=atp_c, adp=adp_c, utp=utp, udp=udp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume balanced supply at 1 U competent sites."),
    degradation(active, 0.05 / T, source="Assume salvage site mean lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, dc: 0 * U}
