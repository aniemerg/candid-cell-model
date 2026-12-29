"""NatC primes ARFRP1 for SYS1-dependent ARL1 recruitment.

At fixed PHETA cargo compare free acetyl-CoA and golgin capture with
varying TGN SYS1. Count one acetyl group from processed through active
forms and one SYS1 in both tethered forms including preloaded upstream.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l07_naa30 import NatCTransfer, natc, donor, coa
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_arfrp1 import upstream
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Acetylation(NatCTransfer):
    source = (
        "PMC5408665 human NAA30-dependent ARFRP1 localization and "
        "doi:10.1038/ncb1120 yeast NatC dependence. Assume one effective "
        "N-terminal transfer per chain with rapid folding around preloaded "
        "GDP. Borrow UBE2M acetylation rate and buffer proton."
    )


class SysRecruitment(Component):
    source = (
        "R-HSA-6814088 human complex in doi:10.1038/ncb1120. Assume one "
        "SYS1 per acetylated ARFRP1, docking precedes nucleotide exchange "
        "with unresolved exchange machinery. No GEF activity assigned to "
        "SYS1. Assume ARL1 recruitment scales of 1/T association and "
        "0.5/T release, 2/T access and Rab18-like 0.25/T effective "
        "hydrolysis. Stable chains, water buffered."
    )
    sites: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(docked, capacity=limit * docked, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    recruit = cycle(rate=association * sites * soluble,
                    per_cycle=[move(1, soluble, docked), spend(1, sites)], publish_extent=True)
    detach = cycle(rate=release * docked, per_cycle=[move(1, docked, soluble), form(1, sites)])
    activate = cycle(rate=exchange * docked * donor,
                     per_cycle=[move(1, docked, active), move(1, donor, displaced)])
    hydrolyze = cycle(rate=reset * active, per_cycle=[move(1, active, docked), form(1, pi)])


nascent, acetylated, sys1, docked = (
    cell.stock(cytosol, name, U) for name in (
        "nascent_arfrp1", "acetyl_arfrp1_gdp", "tgn_free_sys1", "tgn_sys1_acetyl_arfrp1_gdp",
    )
)
parts: tuple[Component, ...] = (
    Acetylation(enzyme=natc, precursor=nascent, acetyl=donor, product=acetylated, spent=coa).named("sys1_acetylation"),
    SysRecruitment(sites=sys1, soluble=acetylated, docked=docked, active=upstream,
                   donor=gtp, displaced=gdp, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (nascent, acetylated, sys1, docked)}
