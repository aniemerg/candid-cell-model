"""UPB-O94851-Q9ULV4. Coronin 1C brings MICAL2 to Arp3B branches.

PMID 34106209 (Galloni et al. 2021, J Cell Biol; HeLa cells and
purified proteins). Arp3 and Arp3B complexes assemble actin about
equally, but Arp3B leaves the network much faster. MICAL2, recruited to
the network by coronin 1C, oxidizes Arp3B Met293 and not Arp3, whose
equivalent residue is a threonine. The effect also needs cortactin.
PMID 27552051 and PMID 15694364 concern MICAL Rab binding, not used.

Retention on coronin 1C moves active cytosolic MICAL2 from bulk
filament oxidation in l12_mical2 to branch sites. There it releases
Arp3B complexes from filaments, which ends their daughter ACTB
addition. Held coronin 1C is unavailable for RAC1 delivery in
l12_coro1c. The existing Arp2/3 cohorts carry ACTR3 (P61158) and are
left untouched. Add one supplied ACTR3B cohort, absent by default.

Compare ACTB added by Arp3B branches, NADPH and oxygen use and bulk
filament oxidation as coronin 1C varies at matched MICAL2. No repair
of oxidized Arp3B and no daughter filament loss are inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l01_arp as arp
from runs.contributions.destinations import filament
from runs.contributions.l01_fgd1 import scaffold
from runs.contributions.l02_arp_sets import VariantGrowth
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_coro1c import carrier
from runs.contributions.l12_mical2 import nadp, nadph, oxygen, writer
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class BranchOxidation(Component):
    source = (
        "PMID 34106209, qualitative. All rates are assumed on the "
        "illustrative U, T scale. One coronin 1C per recruited MICAL2, "
        "with 1 T unit encounter and 2 T residence borrowed from "
        "l12_coro1c. Borrow the l12_mical2 oxidation of 0.5/(U³ T): "
        "one NADPH and one O2 per Met293 sulfoxide, water and protons "
        "buffered. The enzyme is retained. The fixed activity absorbs "
        "FAD loading and the encounter with the branch. Cortactin is "
        "read as a permissive factor, half effective at 1 U, and is "
        "not held. An oxidized complex leaves the filament at once."
    )
    enzyme: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    branch: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    oxidation = parameter(0.5 / (U * U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    recruit = cycle(rate=capture * enzyme * adaptor,
                    per_cycle=[move(1, enzyme, held), spend(1, adaptor)])
    leave = cycle(rate=off * held,
                  per_cycle=[move(1, held, enzyme), form(1, adaptor)])
    debranch = cycle(rate=oxidation * held * branch * donor * oxygen * cofactor / (half + cofactor),
                     per_cycle=[move(1, branch, released), move(1, donor, spent), spend(1, oxygen)],
                     publish_extent=True)


held = cell.stock(cytosol, "coro1c_mical2", U)
free3b = cell.stock(cytosol, "actr3b_arp23_free", U)
bound3b = cell.stock(cytosol, "actr3b_arp23_filament_bound", U)
oxidized3b = cell.stock(cytosol, "actr3b_met293_sulfoxide_arp23", U)
parts: tuple[Component, ...] = (
    BranchOxidation(enzyme=writer, adaptor=carrier, held=held, branch=bound3b,
                    released=oxidized3b, cofactor=scaffold, donor=nadph, spent=nadp,
                    oxygen=oxygen).named("l12_mical2_coro1c_debranch"),
    # Parity with the ACTR3 cohorts: l01_arp side binding at 0.7/(U T) and
    # 0.3/T, and 0.5/(U T) daughter addition. Preassembled and primed.
    arp.SideBinding(polymer=filament, available=free3b, recruited=bound3b).named("l12_arp3b_bind"),
    VariantGrowth(recruited=bound3b, monomer=actb_protein, polymer=filament).named("l12_arp3b_grow"),
    Access(pool=bound3b).named("l12_arp3b_branch_access"),
)
# Held counts one MICAL2 and one coronin 1C. Free, bound and oxidized count
# one ACTR3B complex each. Measured hepatocyte values for CORO1C (PMID
# 35579278: 1.5e5 copies per cell. PMID 29449567: 79.5 and 80.6 h) are
# whole-cell and interphase. They set no local amount or rate here.
start: dict[Stock, Quantity] = {s: 0 * U for s in (held, free3b, bound3b, oxidized3b)}
