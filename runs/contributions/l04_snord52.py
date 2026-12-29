"""R-HSA-6790907. Human fibrillarin-sensitive sites (PMC5597630)
and SNORD52-guided 28S Um3904 (doi:10.1101/2022.09.24.509301,
human stem-cell study). Use early nucleolar GNL3L residence as an
illustrative opportunity to act. No specific protein contact inferred.
One guide assembly allotment includes SNORD52, FBL, SNU13 and NOP56,
requiring a shared NOP58. This is a functional unit without claiming
copy numbers of FBL. Its lifetime is independent of individual protein
half-lives in hepatocyte hours (PMID 29449567).

Only unmarked particles can receive the methyl group. Include both
states in GNL3L and pre-60S totals. Neither GTPBP4 loading nor further
maturation requires methylation. Count SAH production against other
nuclear writers, with buffered proton. Recycle NOP58 at guide retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_gnl3l as early, l06_gtpbp4 as late, l07_kmt2a as donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nop58 import nop58
from runs.nuclear_inventory import cell, nucleus


class GuideMethylation(Component):
    source = (
        "Assume 1 T assembly at unit available partners and 10 T "
        "guide lifetime. Assume 1 T transfer at 1 U guide and 4 U SAM, "
        "as for WBSCR22. Keep the original GNL3L progression rate."
    )
    partners: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    successor: Stock = reads_amount(U)
    freed: Stock = reads_amount(U)
    advanced: Stock = reads_amount(U)
    donor_gtp: Stock = reads_amount(U)
    spent_gdp: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    retirement = parameter(0.1 / T, nonnegative=True)
    transfer = parameter(0.25 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=assembly * partners * protein,
                     per_cycle=[spend(1, partners), spend(1, protein), form(1, active)])
    disassemble = cycle(rate=retirement * active,
                        per_cycle=[spend(1, active), form(1, partners), form(1, protein)])
    methylate = cycle(rate=transfer * active * precursor * sam,
                      per_cycle=[move(1, precursor, marked), move(1, sam, sah)], publish_extent=True)
    handoff = cycle(
        rate=early.processing.progression * marked * donor_gtp * successor,
        per_cycle=[move(1, marked, advanced), move(1, donor_gtp, spent_gdp),
                   spend(1, successor), form(1, freed)],
    )


partners = cell.stock(nucleus, "snord52_fbl_sets_without_nop58", U)
active = cell.stock(nucleus, "active_snord52_fbl", U)
marked = cell.stock(nucleus, "gnl3l_pre60s_um3904", U)
parts: tuple[Component, ...] = (
    Access(pool=early.bound).named("gnl3l_pre60s_access"),
    GuideMethylation(partners=partners, protein=nop58, active=active, precursor=early.bound,
                     marked=marked, sam=donor.sam, sah=donor.sah, successor=late.active,
                     freed=early.active, advanced=late.bound, donor_gtp=gtp, spent_gdp=gdp),
)
start: dict[Stock, Quantity] = {partners: 0 * U, active: 0 * U, marked: 0 * U}
