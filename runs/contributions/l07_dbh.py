"""Separate copper loading from ascorbate use in a VMAT1 granule pulse.

P09172 GO:0004500 and RHEA:19117. PMC8067471 describes ATP7A delivery
to secretory DBH. Human DBH structure PMC4846438 resolves two copper
sites per catalytic unit. Assume both must be filled and that metal stays
bound during turnover. Reuse Cu-ATOX1 before ATP7B delivery. ATP7A gets
its own transfer flux and cannot spend ATP7B-delivered copper.

Follow l11_vmat1's cytosolic ledger for granule contents. Use its cargo
exclusively as dopamine in this comparison. Add an optional ATP7A and
apo-DBH cohort, Cu donor and reduced ascorbate with granule storage.
Count stored plus converted cargo. Copper equivalents in holoenzyme are
twice active units. No copper release or enzyme replacement during this
closed DBH pulse. Water and oxygen are buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l02_atox as copper, l11_vmat1 as granule
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SecretoryDelivery(Component):
    source = "PMC8067471. Borrow ATP7B transfer scale and one effective ATP per Cu."
    loaded: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    deliver = cycle(
        rate=activity * loaded * pump * atp,
        per_cycle=[spend(1, loaded), form(1, apo), form(1, delivered),
                   spend(1, atp), form(1, adp), form(1, pi)],
        publish_extent=True,
    )


class GranuleConversion(Component):
    source = (
        "P09172. Lump both Cu captures into one process with 1 T loading "
        "and conversion scales at unit inputs. Assume no ascorbate recycling."
    )
    copper: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    metalate = cycle(
        rate=loading * copper * copper * apo,
        per_cycle=[spend(2, copper), spend(1, apo), form(1, active)],
    )
    convert = cycle(
        rate=activity * active * substrate * reduced,
        per_cycle=[spend(1, substrate), spend(1, reduced), form(1, product), form(1, oxidized)],
        publish_extent=True,
    )


pump = cell.stock(cytosol, "active_atp7a", U)
delivered = cell.stock(cytosol, "secretory_cu_atp7a", U)
apo = cell.stock(cytosol, "secretory_apo_dbh", U)
active = cell.stock(cytosol, "granule_active_dbh", U)
product = cell.stock(cytosol, "granule_noradrenaline", U)
reduced = cell.stock(cytosol, "granule_ascorbate", U)
oxidized = cell.stock(cytosol, "granule_dehydroascorbate", U)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (pump, delivered, apo, active, product, reduced, oxidized)
}
transfer = SecretoryDelivery(
    loaded=copper.loaded, apo=copper.apo, pump=pump, delivered=delivered,
    atp=atp_c, adp=adp_c, pi=phosphate_c,
)
conversion = GranuleConversion(
    copper=delivered, apo=apo, active=active, substrate=granule.stored,
    product=product, reduced=reduced, oxidized=oxidized,
).named("dbh_granuleconversion")
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=copper.loaded).named("cu_atox1_access"),
    # Copper excess now also draws this cohort to the plasma membrane
    # for efflux (l08_atp7a_efflux, R-HSA-936802), alongside its own
    # retirement, so the owner publishes one allocation for it.
    RemodelerAccess(pool=pump).named("active_atp7a_access"),
    synthesis(pump, 0 * U / T, source="Optional ATP7A cohort without sustained input."),
    degradation(pump, 0.1 / T, source="Borrow ATP7B mean lifetime of 10 T."),
    transfer, conversion,
)
