"""RCC1 N-terminal methylation feeds the chromatin Ran exchange pool.

Q5VVY1 PMID 24090352 and PMID 30417120. Resolve monomethylation by
free NTMT2 on exposed human RCC1 rather than the example Ala substrate.
NTMT1 also starts directly. This isolates substrate handoff, excluding
heterotrimer activation (PMID 30151928). PMID 17435751 supports stronger
chromatin association. Approximate this by faster entry for completed
chains, allowing basal entry before completion. No change to Ran catalysis.

Reassign 0.5 U chromatin RCC1 to bare and compare 0 and 1 U NTMT2.
Follow Ran reload in l08_ran_import and nuclear SAM competition with
CENP-B. Transfer extent equals weighted free methyl counts plus methyl
groups delivered through each recruitment route. One SAH per transfer.
Chromatin RCC1 supply and loss stay with l08_ran_import.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions.l07_camkmt import CamMethyl
from runs.contributions.l07_cenpb import ntmt1
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l08_ran_import import rcc1
from runs.nuclear_inventory import cell, nucleus


class Rcc1Prime(CamMethyl):
    source = "PMID 24090352. Borrow NTMT1 unit monomethylation scale for NTMT2."


class Rcc1Completion(Component):
    source = (
        "PMC4416863 reports similar NTMT1 efficiencies on bare and mono "
        "peptides and about threefold less on di. Apply only this ratio "
        "to the CENP-B dilute rate. Protons buffered. Assume chromatin "
        "entry at 0.25/T, doubled for trimethylated RCC1."
    )
    enzyme: Stock = reads_amount(U)
    zero: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    rate_in = parameter(0.25 / T, nonnegative=True)
    _scale = k * enzyme * donor
    first = cycle(rate=_scale * zero, per_cycle=[move(1, zero, mono), move(1, donor, spent)],
                  publish_extent=True)
    second = cycle(rate=_scale * mono, per_cycle=[move(1, mono, di), move(1, donor, spent)],
                   publish_extent=True)
    third = cycle(rate=_scale * di / 3, per_cycle=[move(1, di, tri), move(1, donor, spent)],
                  publish_extent=True)
    unload0 = flow(source=zero, target=attached, rate=rate_in * zero, publish_total=True)
    unload1 = flow(source=mono, target=attached, rate=rate_in * mono, publish_total=True)
    unload2 = flow(source=di, target=attached, rate=rate_in * di, publish_total=True)
    unload3 = flow(source=tri, target=attached, rate=rate_in * tri * 2, publish_total=True)


ntmt2 = cell.stock(nucleus, "free_active_ntmt2", U)
states = tuple(cell.stock(nucleus, f"rcc1_alpha_me{i}", U) for i in range(4))
bare, mono, di, tri = states
start: dict[Stock, Quantity] = {s: 0 * U for s in (ntmt2, *states)}
parts: tuple[Component, ...] = (
    Rcc1Prime(enzyme=ntmt2, donor=sam, spent=sah, before=bare, after=mono),
    Rcc1Completion(enzyme=ntmt1, zero=bare, mono=mono, di=di, tri=tri,
                   attached=rcc1, donor=sam, spent=sah),
    *(RemodelerAccess(pool=s).named(f"rcc1_alpha_access_{i}") for i, s in enumerate(states[:3])),
    pt.synthesis(ntmt2, 0 * U / T, source="Optional nuclear NTMT2 pulse."),
    pt.degradation(ntmt2, 0.05 / T, source="Borrow NTMT1 20 T lifetime."),
)


# NTMT2 (UniProt Q5VVY1, RHEA:54096) supplies the nucleus pool read by Rcc1Prime.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "NTMT2", ntmt2, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
