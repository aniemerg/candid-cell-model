"""A finite methyl donor cohort can label a subset of nuclear pre-40S.

R03 Q92979 rows 592236-7 (IDA), 592243 (IDA), PMID 20047967 (in vitro
Nep1 specificity, conserved human activity) and UniProt Q92979 Catalytic
activity. Only pseudouridine at human 18S position 1248 is eligible.
Treat the nuclear pre-40S pool as the last opportunity to account for a
nucleolar modification. Timing relative to A1 and processome release
is unresolved. The preassembled processome in l05_processome already
absorbs EMG1 structural function. Track its catalytic activity here.

Assume a well mixed fraction with the target already pseudouridylated.
An unmodified precursor can still exit via the existing transit rule.
A marked precursor takes a separate transit path exactly once. Mark
identity ends at mature 40S entry. Equal transit rates by default make
a delay conditional on an independently chosen transit rate.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount,
    spend, move,
)
from runs.contributions.l06_dhx37 import utp14a
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l09_turnover import Access
from runs import protein_turnover as pt
from runs.contributions import l05_processome as ssu
from runs.nuclear_inventory import cell, nucleus


class Emg1Modification(Component):
    source = (
        "Q92979 GO:0070037. Spend one SAM per modified particle, release "
        "one SAH, omit proton. Assume low substrate encounter kinetics. "
        "At 4 U shared SAM and 0.25 U enzyme the rate coefficient is 0.5/T, "
        "half the ordinary transit rate. All scales are illustrative."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    eligible = parameter(1, within=(0, 1))
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    # l06_riok2 owns the shared 4/T pre-40S allocation.
    methylate = cycle(
        rate=eligible * activity * active * donor * precursor,
        per_cycle=[spend(1, donor), spend(1, precursor), form(1, spent), form(1, modified)],
        publish_extent=True,
    )
    finish = flow(source=modified, target=mature, rate=transit * modified, publish_total=True)


active = cell.stock(nucleus, "active_emg1", U)
unlocalized = cell.stock(nucleus, "nucleoplasmic_emg1", U)
partners = cell.stock(nucleus, "nop14_noc4l_recruitment_sets", U)
occupied = cell.stock(nucleus, "nop14_noc4l_utp14a_emg1", U)
modified = cell.stock(nucleus, "pre_40s_methylated_psi1248", U)
supply = pt.synthesis(unlocalized, 0.025 * U / T, source="Assume active nuclear supply of 0.025 U/T.")
loss = pt.degradation(active, 0.1 / T, source="Balance supply at an illustrative 0.25 U.")
emg1 = Emg1Modification(
    active=active, donor=sam, spent=sah, precursor=ssu.immature, modified=modified, mature=ssu.mature,
)


class NucleolarEntry(Component):
    source = (
        "PMID 27798105. Human EMG1 requires a nucleolar NOP14, NOC4L "
        "and UTP14A subcomplex. Assume a transient delivery encounter "
        "releasing factors before the catalytic window. No pairwise "
        "affinity inferred. Borrow 1/T capture at unit EMG1, one set "
        "and 0.25 U UTP14A, then 1 T residence. Vary sets and compare "
        "DHX37 priming and SNORA13 methylation. Count an occupied set "
        "in EMG1 and UTP14A totals. Loss restricted to localized EMG1."
    )
    cargo: Stock = reads_amount(U)
    sets: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    assembly = parameter(4 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=assembly * cargo * sets * adaptor,
                    per_cycle=[move(1, cargo, bound), spend(1, sets), spend(1, adaptor)])
    deliver = cycle(rate=release * bound,
                    per_cycle=[move(1, bound, localized), form(1, sets), form(1, adaptor)],
                    publish_extent=True)


entry = NucleolarEntry(cargo=unlocalized, sets=partners, adaptor=utp14a,
                       bound=occupied, localized=active)
parts: tuple[Component, ...] = (supply, loss, emg1, entry)
# Pre-existing localized pool. Route only fresh imports through recruitment.
start: dict[Stock, Quantity] = {
    active: 0.25 * U, partners: 1 * U, occupied: 0 * U, unlocalized: 0 * U, modified: 0 * U,
}
