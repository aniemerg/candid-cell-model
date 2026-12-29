"""DENND5A partitions between RAB39B exchange and Golgi tethering.
Compare TFRC recycling and PICK1 traffic at fixed Rab6A-GTP. Held
counts one apo-transferrin receptor cargo, RAB11A-GTP, RAB6A-GTP
and DENND5A. No Golgi fusion or second release of iron.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_asap1_fip3 import rab
from runs.contributions.l01_rab15 import waiting
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dennd5a import gef
from runs.contributions.l11_ric1 import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RecyclingTether(Component):
    source = (
        "Q6IQ26 PMID 17725553 Rab6-dependent R6IP1 targeting and "
        "pericentriolar redistribution of Rab11A and TFRC compartments "
        "without fusion. Select Rab11-binding isoform. Assume one "
        "effector per available TGN RAB6A, one RAB11A per accessible "
        "recycling unit, both GTP states retained. Treat apposition as "
        "transient exclusion from export, DENND5A inaccessible for GEF "
        "activity until release. Borrow RIC1 unit-input encounter and "
        "LZTFL1 2 T sorting time as residence. No Rab6 exchange assigned."
    )
    effector: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    recycling: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    targeting = parameter(1 / (U * T), nonnegative=True)
    tether = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=targeting * effector * golgi, per_cycle=[move(1, effector, site), spend(1, golgi)])
    leave = cycle(rate=release * site, per_cycle=[move(1, site, effector), form(1, golgi)])
    bind = cycle(rate=tether * site * recycling * cargo,
                 per_cycle=[move(1, site, held), spend(1, recycling), spend(1, cargo)], publish_extent=True)
    detach = cycle(rate=release * held,
                   per_cycle=[move(1, held, site), form(1, recycling), form(1, cargo)])


site = cell.stock(cytosol, "tgn_rab6a_dennd5a", U)
held = cell.stock(cytosol, "apposed_rab6a_dennd5a_rab11a_apo_tfrc", U)
parts: tuple[Component, ...] = (
    Access(pool=site).named("rab6ip1_capture_or_release"),
    RecyclingTether(effector=gef, golgi=mobile, site=site, recycling=rab, cargo=waiting, held=held),
)
start: dict[Stock, Quantity] = {site: 0 * U, held: 0 * U}
