"""Q5VUM1 PMID 24954416 and doi:10.1038/s41467-023-44563-7.
Use the post-SDHAF2 flavinylated SDHA in l03_sdha. Upstream release
remains lumped, so the transient three-protein state is unresolved.
Track an auxiliary SDHAF4 pulse alongside the pre-existing direct
assembly route. No catalysis assigned before membrane association.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_sdhb import sdha, sdhb, anchor, active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SuccinateCoreHandoff(Component):
    source = (
        "Assume one SDHAF4 per flavinylated chain and SDHAF4 release "
        "upon encounter with Fe-S-loaded SDHB. Match direct assembly "
        "1 T at unit inputs per encounter. No inferred oxidative loss."
    )
    factor: Stock = reads_amount(U)
    flavin: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    relay: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    handoff = parameter(1 / (U * T), nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * factor * flavin,
                 per_cycle=[move(1, flavin, held), spend(1, factor)])
    release = cycle(rate=handoff * relay * held,
                    per_cycle=[move(1, held, core), spend(1, relay), form(1, factor)],
                    publish_extent=True)
    join = cycle(rate=docking * core * anchor,
                 per_cycle=[move(1, core, ready), spend(1, anchor)], publish_extent=True)


free, held, core = (
    cell.stock(matrix, name, U) for name in ("free_sdhaf4", "sdhaf4_fad_sdha", "sdha_sdhb_core")
)
parts: tuple[Component, ...] = (
    SuccinateCoreHandoff(factor=free, flavin=sdha, held=held, relay=sdhb,
                         core=core, anchor=anchor, ready=active),
    *(Access(pool=s).named(label) for s, label in (
        (free, "sdhaf4_access"), (sdha, "flavinylated_sdha_access"),
        (sdhb, "sdhb_access"), (anchor, "sdhcd_access"),
    )),
    synthesis(free, 0 * U / T, source="Finite extra assembly pulse only."),
    degradation(free, 0.05 / T, source="Borrow free COX20 lifetime."),
)
# Delay anchor delivery and vary SDHAF4. Compare Q reduction on
# arrival. Held, core and active retain one FAD each until retirement.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U, core: 0 * U}


# SDHAF4 (UniProt Q5VUM1, GO:0044183) supplies the matrix pool read by SuccinateCoreHandoff.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and matrix location. Assume
# shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "SDHAF4", free, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
