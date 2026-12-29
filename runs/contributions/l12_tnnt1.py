"""P13805. PMID 18032382 and J Proteome Res 17 (2018) 3333,
Fig 6 support a slow skeletal troponin cohort. PMID 35510366
supports TNNT1 interaction with TPM3. Use preassembled TPM3-bearing
dimers. Treat l01_tnni3.c as the common TNNC1 isoform, supplying
TNNI1 and TNNT1 instead of the cardiac partners for this comparison.
No transfer of a variant binding effect.

At fixed mature ACTA1 and TNNC1 vary TNNT1. Compare calcium left
for SERCA. Each regulated segment contains seven ACTA1 with ADP,
one tropomyosin dimer and one of each troponin subunit. Count one
exchangeable Ca per permissive unit, structural sites buffered.
No cardiac motor output from these skeletal units.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cardiac import CardiacGate, calcium
from runs.contributions.l09_turnover import Access
from runs.contributions.l01_tnni3 import TroponinAssembly, c
from runs.contributions.l12_acta1 import retained
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SlowDecoration(Component):
    source = (
        "Borrow l01_actc1 seven-actin segment, 1 T decoration at "
        "unit partner inputs. Use shared TNNC1 capture up to 2/T."
    )
    sensor: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    tpm: Stock = reads_amount(U)
    tnn: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(sensor, capacity=limit * sensor, grant=proportional)
    bind = parameter(1 / (U * U * T), nonnegative=True)
    decorate = cycle(rate=bind * actin * tpm * tnn / 7,
                     per_cycle=[spend(7, actin), spend(1, tpm), spend(1, tnn), form(1, closed)],
                     publish_extent=True)


class SlowGate(CardiacGate):
    source = "Transfer one TNNC1 regulatory site and 1/T opening at unit Ca and 1/T closing."


i, t, pair, trimer, tpm, closed, opened = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_tnni1", "free_tnnt1", "tnnc1_tnni1", "slow_skeletal_troponin",
        "skeletal_tpm3_dimers", "slow_acta1_blocked", "slow_acta1_permissive",
    )
)
parts: tuple[Component, ...] = (
    TroponinAssembly(calcium_sensor=c, inhibitor=i, anchor=t, pair=pair, trimer=trimer).named("slow_tnn"),
    SlowDecoration(sensor=c, actin=retained, tpm=tpm, tnn=trimer, closed=closed),
    SlowGate(calcium=calcium, closed=closed, permissive=opened),
    # Thin-filament decoration here and the TMOD1 N-terminal contact in
    # l12b_tmod1_tpm3 both claim these dimers, which carried no allocation
    # policy. Add the one policy here, in the owner's file, at two uses per T.
    Access(pool=tpm).named("skeletal_tpm3_dimer_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
