"""Bound the existing CMP-Neu5Ac antiport by carrier occupancy.

Only the l06_st6galnac2 exchange consumes this cytosolic donor. Its
one-for-one CMP return and luminal supply stay coupled at the granted
extent. Increase sialin salvage while holding luminal CMP fixed initially
and follow donor remaining for both ST3GAL1 and ST6GALNAC2.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l03_dystroglycan import cmp
from runs.contributions.l06_st6galnac2 import carrier, cytosolic_donor


class SialateCapacity(Component):
    source = (
        "P78382 RHEA:67724. UniProt reports 60 micromolar apparent Km "
        "for CMP-Neu5Ac (PMID 12682060 human transporter substrate "
        "recognition in vitro). Assume 1 cytosolic donor U represents "
        "60 micromolar for this comparison. Give luminal CMP a separate "
        "illustrative 1 U half-response. Set 1/T turnover per carrier "
        "to match the original dilute two-substrate slope. The grant "
        "caps the existing request, with no second exchange or extra "
        "carrier factor. Assume negligible CDP-ribitol occupancy."
    )
    transporter: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    half_donor = parameter(1 * U, within=(0.001, 1000))
    half_counter = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _limit = turnover * transporter * donor / (half_donor + donor) * counter / (half_counter + counter)
    access = share(donor, capacity=_limit, grant=proportional)


capacity = SialateCapacity(transporter=carrier, donor=cytosolic_donor, counter=cmp)
parts: tuple[Component, ...] = (capacity,)
start: dict[Stock, Quantity] = {}
