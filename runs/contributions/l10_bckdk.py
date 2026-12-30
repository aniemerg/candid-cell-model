"""BCKDK O14874, RHEA:17301. One regulatory E1 site per effective
l05_dbt catalytic unit. Human E1 Ser292-alpha phosphorylation blocks
lipoyl-domain binding (PMID 15576032). Borrow PPM1K reversal from mice
and cells (PMID 19411760). Buffer water, protons and divalent ions.

More kinase at fixed matrix ATP initially diverts active units into the
inactive pool, reducing subsequent KIC demand against BCAT1. Switching
conserves BCKDH and ATP+ADP. Assume immediate phosphate salvage upon
inactive unit degradation. Assume equal forward and reverse capacities
at 1 U catalysts, 3 U ATP and equal target stocks. No hours/T calibration
for the hepatocyte BCKDK half-life (PMID 29449567).
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l05_dbt import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BckdhSwitch(Component):
    source = __doc__
    kinase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(0.1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(0.3 / (U * T), nonnegative=True)
    decay = parameter(0.1 / T, nonnegative=True)  # match active complex loss
    disable = cycle(rate=transfer * kinase * on * atp,
                    per_cycle=[move(1, on, off), move(1, atp, adp)], publish_extent=True)
    restore = cycle(rate=hydrolysis * phosphatase * off,
                    per_cycle=[move(1, off, on), form(1, pi)], publish_extent=True)
    salvage = cycle(rate=decay * off, per_cycle=[spend(1, off), form(1, pi)],
                    publish_extent=True)


bckdk = cell.stock(matrix, "active_bckdk", U)
ppm1k = cell.stock(matrix, "active_ppm1k", U)
inactive = cell.stock(matrix, "bckdh_e1_phosphorylated", U)
switch = BckdhSwitch(kinase=bckdk, phosphatase=ppm1k, on=active, off=inactive,
                     atp=atp_m, adp=adp_m, pi=phosphate)
parts: tuple[Component, ...] = (
    switch, Access(pool=active).named("active_bckdh_access"),
    Access(pool=inactive).named("phospho_bckdh_access"),
    *(process for enzyme in (bckdk, ppm1k) for process in (
        synthesis(enzyme, 0.05 * U / T, source="Assume replacement at 1 U with full translation."),
        degradation(enzyme, 0.05 / T, source="Assume regulators persist twice as long as BCKDH."),
    )),
)
start: dict[Stock, Quantity] = {bckdk: 1 * U, ppm1k: 1 * U, inactive: 0 * U}


# PPM1K (UniProt Q8N3J5, RHEA:77247) supplies the matrix pool read by BckdhSwitch.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and matrix location. Assume
# shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth_ppm1k = expression_sources.replace_supply(
    parts, "PPM1K", ppm1k, route="matrix", existing_message=True,
)
parts = expression_birth_ppm1k.parts
start.update(expression_birth_ppm1k.start)
