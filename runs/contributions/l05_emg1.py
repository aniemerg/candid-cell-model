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
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount,
    share, spend,
)
from runs import protein_turnover as pt
from runs.contributions import l05_processome as ssu
from runs.nuclear_inventory import cell, nucleus


class Emg1Modification(Component):
    source = (
        "Q92979 GO:0070037. Spend one SAM per modified particle, release "
        "one SAH, omit proton. Assume low substrate encounter kinetics. "
        "At 1 U SAM and 0.25 U enzyme the rate coefficient is 0.5/T, "
        "half the ordinary transit rate. All scales are illustrative."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    eligible = parameter(1, within=(0, 1))
    activity = parameter(2 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)
    methylate = cycle(
        rate=eligible * activity * active * donor * precursor,
        per_cycle=[spend(1, donor), spend(1, precursor), form(1, spent), form(1, modified)],
        publish_extent=True,
    )
    finish = flow(source=modified, target=mature, rate=transit * modified, publish_total=True)


active = cell.stock(nucleus, "active_emg1", U)
sam = cell.stock(nucleus, "sam", U)
sah = cell.stock(nucleus, "sah", U)
modified = cell.stock(nucleus, "pre_40s_methylated_psi1248", U)
supply = pt.synthesis(active, 0.025 * U / T, source="Assume active nuclear supply of 0.025 U/T.")
loss = pt.degradation(active, 0.1 / T, source="Balance supply at an illustrative 0.25 U.")
emg1 = Emg1Modification(
    active=active, donor=sam, spent=sah, precursor=ssu.immature, modified=modified, mature=ssu.mature,
)
parts: tuple[Component, ...] = (supply, loss, emg1)
# Only follow supplied SAM pulses. No estimate of total endogenous SAM.
start: dict[Stock, Quantity] = {active: 0.25 * U, sam: 0 * U, sah: 0 * U, modified: 0 * U}
