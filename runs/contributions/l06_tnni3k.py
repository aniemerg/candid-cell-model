"""At fixed PAK3 and calcium vary TNNI3K. Follow access to the
PAK3 branch and ATP available to myosin. Count one regulatory unit
and two phosphates per marked unit, plus one calcium while open.
Do not transfer PAK3 sensitivity changes or infer mechanical output.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_cardiac import CardiacGate, CardiacMotor, blocked, calcium, heads
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PairedTroponinMark(Component):
    source = (
        "Q59H18 PMID 23369981 direct phosphorylation of cardiac "
        "troponin I at reported Ser43 and Thr143 in vitro. Assume "
        "co-modification on accessible calcium-free units. Exclude "
        "mixed kinase states during the pulse. Borrow PAK3 unit donor "
        "time per transfer and 4 T effective reset for the pair. "
        "Retain baseline gating and motor rates pending paired-site data."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    recovery = parameter(0.25 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * substrate * atp,
                 per_cycle=[move(1, substrate, marked), move(2, atp, adp)], publish_extent=True)
    reset = cycle(rate=recovery * marked,
                  per_cycle=[move(1, marked, substrate), form(2, pi)], publish_extent=True)


active, marked, opened = (cell.stock(cytosol, name, U) for name in (
    "active_tnni3k", "thin_unit_tnni3k_2p", "thin_unit_tnni3k_2p_ca",
))
# Newly supplied TNNI3K must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_tnni3k
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as tnni3k_location
from runs.nuclear_inventory import cell as tnni3k_inventory
from runs.contributions.l09_turnover import Access as tnni3k_access
tnni3k_unloaded = tnni3k_inventory.stock(tnni3k_location, "tnni3k_unloaded", U)
tnni3k_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    PairedTroponinMark(kinase=active, substrate=blocked, marked=marked, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=marked).named("tnni3k_marked_access"),
    CardiacGate(calcium=calcium, closed=marked, permissive=opened).named("tnni3k_gate"),
    CardiacMotor(units=opened, heads=heads, atp=atp_c, adp=adp_c).named("tnni3k_motor"),
    synthesis(tnni3k_unloaded, 0 * U / T, source="Optional myofilament-accessible kinase cohort."),
    degradation(tnni3k_unloaded, tnni3k_retirement, source="Assume 10 T mean lifetime exceeds marking time."),
)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U, opened: 0 * U}
start[tnni3k_unloaded] = 0 * U
parts = (*parts,
    tnni3k_access(pool=tnni3k_unloaded).named("bl_tnni3k_unloaded_access"),
    tnni3k_access(pool=active).named("bl_tnni3k_competent_access"),
)
