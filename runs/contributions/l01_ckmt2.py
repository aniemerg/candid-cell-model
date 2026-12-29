"""Compare free ANT1 export with local phosphocreatine production.
Count both coupled states in ANT1 and CKMT2. Each holds one outward
nucleotide. Only nucleotide exchange crosses the inner membrane. Free
CKMT2 acts on the same accessible pools as CKMT1 in this muscle pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_ant1 import active as ant, transport
from runs.contributions.l10_ckmt1 import free, charged, kinase
from runs.contributions.l10_creatine import CreatineBuffer
from runs.contributions.l10_exchange import atp_c, adp_c, atp_m, adp_m
from runs.contributions.l10_respiration import gradient
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CreatineChannel(Component):
    source = (
        "P17540 RHEA:17157. Biophys J PII S0006349504735559 models "
        "direct transfer in isolated heart mitochondria. Approximate "
        "one CKMT2 site coupled to one ANT1 during polarized export. "
        "Assume 1 T assembly at unit inputs and 2 T contact lifetime. "
        "Borrow ANT1 drive and ATP saturation with resident ADP, and "
        "CKMT1 apparent equilibrium at equal local nucleotide occupancy. "
        "Use 1/T reverse hazard at unit PCr and twice unit allocation."
    )
    ck: Stock = reads_amount(U)
    ant: Stock = reads_amount(U)
    local_adp: Stock = reads_amount(U)
    local_atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    matrix_atp: Stock = reads_amount(U)
    matrix_adp: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    cr: Stock = reads_amount(U)
    pcr: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recovery = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    ck_access = share(ck, capacity=ceiling * ck, grant=proportional)
    ant_access = share(ant, capacity=ceiling * ant, grant=proportional)
    adp_access = share(local_adp, capacity=ceiling * local_adp, grant=proportional)
    atp_access = share(local_atp, capacity=ceiling * local_atp, grant=proportional)
    dock = cycle(rate=binding * ck * ant * adp,
                 per_cycle=[spend(1, ck), spend(1, ant), move(1, adp, local_adp)])
    leave = cycle(rate=release * local_adp,
                  per_cycle=[form(1, ck), form(1, ant), move(1, local_adp, adp)])
    escape = cycle(rate=release * local_atp,
                   per_cycle=[form(1, ck), form(1, ant), move(1, local_atp, atp)])
    swap = cycle(rate=transport.turnover * local_adp * drive / (drive + 1 * U)
                      * matrix_atp / (matrix_atp + 1 * U),
                 per_cycle=[move(1, matrix_atp, matrix_adp), move(1, local_adp, local_atp),
                            spend(1, drive)], publish_extent=True)
    store = cycle(rate=recovery * local_atp * cr / kinase.ratio,
                  per_cycle=[move(1, local_atp, local_adp), move(1, cr, pcr)], publish_extent=True)
    recover = cycle(rate=recovery * local_adp * pcr,
                    per_cycle=[move(1, local_adp, local_atp), move(1, pcr, cr)])


active = cell.stock(matrix, "ims_active_ckmt2", U)
waiting = cell.stock(matrix, "ims_ant1_ckmt2_adp", U)
loaded = cell.stock(matrix, "ims_ant1_ckmt2_atp", U)
parts: tuple[Component, ...] = (
    CreatineBuffer(enzyme=active, free=free, charged=charged, atp=atp_c, adp=adp_c).named("ckmt2"),
    CreatineChannel(ck=active, ant=ant, local_adp=waiting, local_atp=loaded, adp=adp_c, atp=atp_c,
                    matrix_atp=atp_m, matrix_adp=adp_m, drive=gradient, cr=free, pcr=charged),
    synthesis(active, 0 * U / T, source="Optional imported sarcomeric CK pulse."),
    degradation(active, 0.05 / T, source="Borrow CKMT1 lifetime outside contacts."),
)
start: dict[Stock, Quantity] = {active: 0 * U, waiting: 0 * U, loaded: 0 * U}
