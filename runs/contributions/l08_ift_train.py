"""Add optional dynein-bearing trains alongside l11_cplane departures.

Reactome R-HSA-5624949, PMID 29903877 and doi:10.1038/nsmb.3391.
Assume canonical human KIF3AB-KAP3 and inactive dynein-2 variant 7 as
passenger. Represent one effective particle equivalent per launch,
counted once in each motor, IFT-B and peripheral IFT-A balance. Assume
core IFT-A permissive as in l11_cplane. No molecular train length inferred.
Compare equal basal loads with and without a passenger pulse. Track
late endosome motion while KIF3 is occupied and distal turnaround.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l01_turnaround import arriving
from runs.contributions.l08_dynein2 import tip
from runs.contributions.l08_kif3 import motor
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_cplane import slots
from runs.contributions.l12_cplane import localized
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DyneinBearingTrain(Component):
    source = (
        "Coarse simultaneous capture at 1 T for unit inputs. Use existing "
        "IFT-A allocation. Allow two free kinesin pools per T for capture "
        "and retirement. Borrow one ATP budget unit per trip with rapid "
        "motor and slot recovery at unloading. Ignore retirement in transit."
    )
    passenger: Stock = reads_amount(U)
    kinesin: Stock = reads_amount(U)
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    train: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * U * T), nonnegative=True)
    trip = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(kinesin, capacity=ceiling * kinesin, grant=proportional)
    build = cycle(
        rate=assembly * passenger * kinesin * a * b,
        per_cycle=[spend(1, passenger), spend(1, kinesin), spend(1, a), spend(1, b), form(1, train)],
    )
    arrive = cycle(
        rate=trip * train * atp,
        per_cycle=[spend(1, train), form(1, kinesin), form(1, b), form(1, distal),
                   form(1, delivered), move(1, atp, adp)], publish_extent=True,
    )


passenger = cell.stock(cytosol, "basal_inhibited_dynein2v7", U)
train = cell.stock(cytosol, "assembled_anterograde_dynein_train", U)
traffic = DyneinBearingTrain(passenger=passenger, kinesin=motor, a=localized, b=slots,
                             train=train, distal=tip, delivered=arriving, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (traffic,)
# Supply this passenger instead of seeding l01_turnaround.arriving.
start: dict[Stock, Quantity] = {passenger: 0 * U, train: 0 * U}
