"""The long MICAL2 isoform holds one or two GTP-Rab8A on its bMERB domain.

UPB-O94851-P61006 (UniProtKB 2026_04, O94851 SUBUNIT and DOMAIN, citing
PMID 27552051, Rai 2016, eLife; crystal structures and calorimetry of
bMERB domains). The C-terminal Rab-binding domain, residues 1796 to
1945, binds GTP-bound RAB8A, RAB10, RAB13 and RAB15, and for RAB8A may
hold two molecules at once through a high and a low affinity site.
Only the full-length isoform (isoform 7, displayed) carries that
domain. Isoforms 1 to 6, including the MANE Select isoform 1, end
before it. The entry reports no autoinhibition for MICAL2, unlike the
Rab8-activated MICAL1 of l12_rab8_mical1.

Supported consequence, partner availability: each held Rab8A stays
GTP-loaded and off the shared pool, so PKD2 delivery, MICAL1, JRAB,
JFC1 and the other Rab8A effectors see less of it. Held MICAL2 stays
on Rab8 membranes: it is not imported into the nucleus (l12_mical2_
nucleus), not retired and not taken by coronin 1C. That reconciles
the listed nuclear MICAL2 with membrane Rab8A through the cytosolic
enzyme of l12_mical2.

Catalysis is kept, not changed. Held enzyme oxidizes filament ACTB at
the l12_mical2 rate, since neither activation nor inhibition by Rab8
is established for MICAL2. MSRB1 repair stays with l12_mical2.

RAB8A hepatocyte copies (5e5, PMID 35579278 EV2 Table 3 row 4821) and
half-lives (58.703 and 54.046 h, PMID 29449567 Data 2 row 3832) are
whole-cell, set no U and no loss here. Existing routes own Rab8A.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l06_sema3b import oxidized
from runs.contributions.l08_rabin8 import active
from runs.contributions.l12_mical2 import nadp, nadph, oxygen, writer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BivalentRabHold(Component):
    source = (
        "PMID 27552051 through UniProt O94851: two sites, high and low "
        "affinity, GTP form only. No constants were taken. Assumed: "
        "1/(U T) capture at both sites, 2 T residence at the first and "
        "a fourfold shorter 0.5 T at the second. The first site fills "
        "first, an ordering used for bookkeeping. Require release "
        "before GAP action, as l12_rab8_mical1 does. rbd is 1 for the "
        "bMERB-bearing isoform 7 and 0 for the short isoforms. "
        "Intermediate values scale the encounter and do not create a "
        "protected short-isoform subpool. Oxidation borrows the "
        "l12_mical2 0.5/(U^3 T) with one NADPH and one O2 per event."
    )
    enzyme: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    rbd = parameter(1, within=(0, 1))
    on = parameter(1 / (U * T), nonnegative=True)
    off_high = parameter(0.5 / T, nonnegative=True)
    off_low = parameter(2 / T, nonnegative=True)
    oxidation = parameter(0.5 / (U * U * U * T), nonnegative=True)
    first = cycle(
        rate=on * rbd * enzyme * rab,
        per_cycle=[spend(1, enzyme), spend(1, rab), form(1, single)],
        publish_extent=True,
    )
    leave = cycle(
        rate=off_high * single,
        per_cycle=[spend(1, single), form(1, enzyme), form(1, rab)],
    )
    second = cycle(rate=on * single * rab, per_cycle=[move(1, single, double), spend(1, rab)])
    drop = cycle(rate=off_low * double, per_cycle=[move(1, double, single), form(1, rab)])
    oxidize = cycle(
        rate=oxidation * (single + double) * polymer * donor * oxygen,
        per_cycle=[move(1, polymer, damaged), move(1, donor, spent), spend(1, oxygen)],
        publish_extent=True,
    )


single = cell.stock(cytosol, "rab8a_gtp_mical2", U)
double = cell.stock(cytosol, "two_rab8a_gtp_mical2", U)
# GTP-Rab8A, cytosolic MICAL2, filament ACTB, NADPH and oxygen keep the
# policies their modules already publish. None is added here.
parts: tuple[Component, ...] = (
    BivalentRabHold(enzyme=writer, rab=active, single=single, double=double, polymer=filament,
                    damaged=oxidized, donor=nadph, spent=nadp,
                    oxygen=oxygen).named("l12b_mical2_rab8a_hold"),
)
# Compare PKD2 delivery, nuclear MICAL2 import and oxidized ACTB at equal
# Rabin8 input as cytosolic MICAL2 varies, with rbd 1 or 0. Rab8A total
# adds single plus twice double. MICAL2 total adds single plus double.
start: dict[Stock, Quantity] = {single: 0 * U, double: 0 * U}
