"""At fixed ER phosphatidate, increasing CTDNEP1-NEP1R1 accelerates
lipin recruitment, feeding the ER DAG pool for CEPT1 and TMEM68.
Count one regulatory and one lipid phosphate separately by extent.
Each phosphatidate supplies a single DAG backbone. Surface and
mitochondrial lipid pools remain separate.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share,
)
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_pigg import dag
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LipinRecruitment(Component):
    source = (
        "O95476 RHEA:20629. PMID 38776127 supports stabilized ER "
        "CTDNEP1-NEP1R1 regulating lipin 1 in membrane synthesis. "
        "PMID 23426360 supports charge-dependent lipin recruitment. "
        "Model a permissive surface and last regulatory serine removal "
        "followed by rapid docking. Omit redissociation on this pulse. "
        "Mg, water and protons buffered. Assume one T for each step "
        "with unit partners and no separate catalytic enhancement."
    )
    complex: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    pa: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    recruit = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    expose = cycle(rate=recruit * complex * pending,
                   per_cycle=[move(1, pending, membrane), form(1, pi)], publish_extent=True)
    supply = cycle(rate=hydrolysis * membrane * pa,
                   per_cycle=[move(1, pa, dag), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "er_ctdnep1_nep1r1", U)
pending = cell.stock(cytosol, "lipin1_last_phosphoserine", U)
membrane = cell.stock(cytosol, "er_active_lipin1", U)
pa = cell.stock(cytosol, "er_phosphatidate", U)
route = LipinRecruitment(complex=active, pending=pending, membrane=membrane,
                         pa=pa, dag=dag, pi=phosphate_c)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume assembled supply balanced at 1 U."),
    degradation(active, 0.05 / T, source="Assume protected complex persists for 20 T."),
    synthesis(pending, 0 * U / T, source="Finite premarked lipin cohort only."),
    degradation(membrane, 0.1 / T, source="Assume 10 T active lifetime after recruitment."),
    SharedDraw(pool=pa).named("cytosol_er_phosphatidate_shared_draw"),
)
start: dict[Stock, Quantity] = {active: 1 * U, pending: 0 * U, membrane: 0 * U, pa: 0 * U}
