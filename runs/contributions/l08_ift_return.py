"""Coincident tip cohorts can form a joint retrograde train.

Reactome R-HSA-5624952 and PMID 15269286 support dynein-2-dependent
retrograde traffic. Use unloaded IFT74/81 as an IFT-B marker and distal
peripheral material as an IFT-A marker. Assume accessory train subunits
permissive. Pair one equivalent of each with one active variant-7 motor,
an illustrative allocation rather than measured human stoichiometry.
Leave existing independent returns available outside this joint cohort.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l06_ift74 import empty, returning
from runs.contributions.l08_dynein2 import cilium, motor, tip
from runs.contributions.l08_ift_train import passenger
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_cplane import available
from runs.nuclear_inventory import cell


class JointIftReturn(Component):
    source = (
        "Assume 1 T assembly at unit inputs. Match l05_dynein8 tip "
        "allocation on the two other inputs. Borrow l08_dynein2 trip "
        "time and ATP budget. Assume immediate motor inactivation at "
        "base and no loss while committed to a train."
    )
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    train: Stock = reads_amount(U)
    peripheral: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    motor_access = share(motor, capacity=ceiling * motor, grant=proportional)
    site_access = share(b, capacity=ceiling * b, grant=proportional)
    remodel = cycle(rate=assembly * a * b * motor,
                    per_cycle=[spend(1, a), spend(1, b), spend(1, motor), form(1, train)])
    arrive = cycle(
        rate=transit * train * atp,
        per_cycle=[spend(1, train), form(1, peripheral), form(1, sites), form(1, inhibited),
                   move(1, atp, adp)], publish_extent=True,
    )


train = cell.stock(cilium, "assembled_joint_retrograde_ift", U)
traffic = JointIftReturn(a=tip, b=returning, motor=motor, train=train, peripheral=available,
                         sites=empty, inhibited=passenger, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (traffic,)
# At equal distal loads vary assembly and follow availability for tubulin
# reload and passenger return. Count train once in all three inventories.
start: dict[Stock, Quantity] = {train: 0 * U}
