"""Q9UKI2. PMC11952830 Fig 6, purified SEPT2/6/7 with CDC42EP3
modestly increased apparent nucleation with little elongation effect.
Represent additional seeds only. Borrow CDC42-dependent partitioning
from BORG3 (PMID 11584266) as a hypothesis for BORG2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_cdc42ep2 import EffectorBuffer
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_fgd5 import gtp
from runs.contributions.l12_cdc42ep5 import pair
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class SeptinSeeds(Component):
    source = (
        "Count two SEPT6/7 pairs plus two cytosolic SEPT2 per stable "
        "hexamer. Assume rapid filament association, one BORG2 docking "
        "opportunity per hexamer and 1 T assembly at unit set inputs. "
        "Assume one effective trimer seed per 20 T per occupied unit "
        "at 1 U monomer, buffered nucleotide. Existing turnover returns "
        "incorporated ACTB. No change in elongation kinetics."
    )
    pair: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    rod: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    nucleation = parameter(0.05 / (U * U * U * T), nonnegative=True)
    build = cycle(rate=assembly * (pair / 2) * (two / 2),
                  per_cycle=[spend(2, pair), spend(2, two), form(1, rod)])
    seed = cycle(rate=nucleation * bound * monomer * monomer * monomer,
                 per_cycle=[spend(3, monomer), form(3, polymer)], publish_extent=True)


class ScaffoldBinding(EffectorBuffer):
    source = "Use 1/(U T) binding and 2 T residence for one BORG2 per rod equivalent."


two, rod, mobile, held, bound = (
    cell.stock(cytosol, name, U) for name in (
        "cytosolic_sept2", "sept267_hexamer", "mobile_cdc42ep3",
        "cdc42_gtp_cdc42ep3", "sept267_cdc42ep3",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("sept6_7_pair_access"),
    Access(pool=mobile).named("cdc42ep3_access"),
    EffectorBuffer(switch=gtp, effector=mobile, bound=held).named("borg2_cdc42"),
    ScaffoldBinding(switch=rod, effector=mobile, bound=bound),
    SeptinSeeds(pair=pair, two=two, rod=rod, bound=bound, monomer=actb_protein, polymer=filament),
)
# Compare BORG3 occupancy and monomer use across soluble SEPT2 inputs.
# Each rod or bound state holds two of each septin. Count held in CDC42.
start: dict[Stock, Quantity] = {s: 0 * U for s in (two, rod, mobile, held, bound)}
