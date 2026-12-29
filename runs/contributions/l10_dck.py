"""At equal deoxycytidine pulse compare dCMP delivery to DCTD
and CMPK1 with and without free UTP. Count one dCMP per nucleotide
donor spent, preserving adenylates and uridylates separately.
Matrix TK2 and the reserved glycan UTP pool remain distinct.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dctd import dcmp
from runs.contributions.l03_pde1a import guk1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pnp_dg import dg
from runs.contributions.l10_pyruvate import dgdp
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
    guanosine: Stock = reads_amount(U)
    monophosphate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    utp: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    weight = parameter(0.07, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    # MAR04600 cytosolic chemistry uses P27707 DCK (PMID 12808445),
    # keeping DGUOK in the matrix. Assume common 1 U nucleoside
    # midpoint and use the same ATP weight. Restrict the purine
    # branch to ATP transfer. UTP occupancy excludes this route.
    _capacity = turnover * enzyme / (1 * U + nucleoside + guanosine)
    _shared = _capacity / (0.01 * U + utp + weight * atp)
    _rate = _shared * nucleoside
    purine = cycle(rate=_shared * guanosine * weight * atp,
                   per_cycle=[move(1, guanosine, monophosphate), move(1, atp, adp)],
                   publish_extent=True)
    adenine = cycle(
        rate=_rate * weight * atp,
        per_cycle=[move(1, nucleoside, product), move(1, atp, adp)], publish_extent=True,
    )
    uracil = cycle(
        rate=_rate * utp,
        per_cycle=[move(1, nucleoside, product), move(1, utp, udp)], publish_extent=True,
    )


class DeoxyGuanosineKinaseStep(Component):
    source = (
        "Reactome GUK1 phosphorylates (d)GMP to (d)GDP. Assume "
        "1/(U² T) dilute coefficients both ways, low GMP occupancy. "
        "Net two ATP to ADP per dG reaching PKLR as dGDP."
    )
    enzyme: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * T), nonnegative=True)
    charge = cycle(rate=rate * enzyme * mono * atp,
                   per_cycle=[move(1, mono, di), move(1, atp, adp)], publish_extent=True)
    return_phosphate = cycle(rate=rate * enzyme * di * adp,
                             per_cycle=[move(1, di, mono), move(1, adp, atp)], publish_extent=True)


active = cell.stock(cytosol, "active_dck", U)
dgmp = cell.stock(cytosol, "dgmp", U)
dc = cell.stock(cytosol, "deoxycytidine", U)
route = DeoxycytidineRecovery(enzyme=active, nucleoside=dc, product=dcmp,
                              guanosine=dg, monophosphate=dgmp,
                              atp=atp_c, adp=adp_c, utp=utp, udp=udp)
parts: tuple[Component, ...] = (
    route,
    DeoxyGuanosineKinaseStep(enzyme=guk1, mono=dgmp, di=dgdp, atp=atp_c, adp=adp_c),
    Access(pool=dg).named("deoxyguanosine_access"),
    Access(pool=dgdp).named("dgdp_access"),
    synthesis(active, 0.05 * U / T, source="Assume balanced supply at 1 U competent sites."),
    degradation(active, 0.05 / T, source="Assume salvage site mean lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, dc: 0 * U, dgmp: 0 * U}
