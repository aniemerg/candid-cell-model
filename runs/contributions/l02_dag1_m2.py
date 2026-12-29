"""A brain-context DAG1 cohort draws on POMT, COPII and Golgi donors.

R-HSA-5615637. Use sites distinct from the M3-specific l10_pomgnt2
cohort. Count one representative site per exported molecule. Shared
POMT1:POMT2 initiates the site on the luminal ER face. Free Golgi
POMGNT1 supplies beta1,2 GlcNAc before MGAT5B adds beta1,6 GlcNAc
(PMID 14617637, glycan MS). Assume the assigned site is accessible
to both enzymes. Hold the resulting M2 branch before further extension.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_dolichol import dol_p
from runs.contributions.l02_pomgnt1 import scaffold
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_copii import Budding, free
from runs.contributions.l11_slc35a5 import lumen
from runs.contributions.l12_pigb import MannoseTransfer, donor, pomt
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OManExtension(Component):
    source = (
        "PMID 14617637. Assume one UDP-GlcNAc per step, matched 1/T "
        "rates at unit inputs like the ER POMT transfer. Take the limiting "
        "case of POMGNT1 inaccessible while scaffolding FKTN."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    extend = cycle(rate=activity * active * substrate * sugar,
                   per_cycle=[move(1, substrate, product), move(1, sugar, released)], publish_extent=True)


bare = cell.stock(cytosol, "er_dag1_m2_eligible", U)
mannosylated = cell.stock(cytosol, "er_dag1_m2_oman", U)
loaded = cell.stock(cytosol, "copii_dag1_m2", U)
outbound = cell.stock(cytosol, "outbound_dag1_m2", U)
arrived = golgi_stock("dag1_m2_oman")
m1 = golgi_stock("dag1_core_m1")
m2 = golgi_stock("dag1_core_m2")
mgat5b = golgi_stock("active_mgat5b")
initiate = MannoseTransfer(active=pomt, donor=donor, carrier=dol_p, target_site=bare,
                           product=mannosylated).named("dag1_m2_initiation")
export = Budding(cargo=mannosylated, capacity=free, loaded=loaded, outbound=outbound,
                 arrived=arrived).named("dag1_m2_export")
first = OManExtension(active=scaffold, substrate=arrived, product=m1, sugar=lumen,
                      released=udp).named("dag1_pomgnt1")
branch = OManExtension(active=mgat5b, substrate=m1, product=m2, sugar=lumen,
                       released=udp).named("dag1_mgat5b")
parts: tuple[Component, ...] = (
    initiate, export, first, branch,
    synthesis(mgat5b, 0.05 * U / T, source="Assume steady delivery at unit abundance."),
    degradation(mgat5b, 0.05 / T, source="Match POMGNT1 illustrative 20 T lifetime."),
)
# At equal positive Dol-P-Man and UDP-GlcNAc input compare M2 with or
# without competing GPI precursor. Count one carrier returned per initiation
# and M1 + 2*M2 UDP produced. No brain-specific client in default context.
start: dict[Stock, Quantity] = {
    bare: 0 * U, mannosylated: 0 * U, loaded: 0 * U, outbound: 0 * U,
    arrived: 0 * U, m1: 0 * U, m2: 0 * U, mgat5b: 1 * U,
}
