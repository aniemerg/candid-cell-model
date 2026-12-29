"""Q96PS8 RHEA:29675. doi:10.1038/s41467-018-07176-z,
human adipocyte and reconstituted AQP10 studies support a
cytosolic acid-sensitive gate specific to glycerol. Let the same
pore cohort also carry water under the shared osmotic approximation.
Only glycerol permeability responds to proton availability.

Compare GK capture after LIPE release at matched AQP7 delivery
and different cytosolic proton inputs. Count both glycerol pools
and water separately. No proton translocation by this channel.
Glycerol is omitted from the existing Na/K/Cl osmole proxy.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l12_aqp8 as water
from runs.contributions.l08_aqp3 import glycerol, outside
from runs.contributions.l10_mct1 import h_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcidSensitivePore(Component):
    source = (
        "Assume rapid proton sensing with 1 U midpoint. No pH "
        "calibration. Borrow AQP3 open permeability and equal volumes "
        "on both sides, neglecting basal passage at zero protons."
    )
    pores: Stock = reads_amount(U)
    protons: Stock = reads_amount(U)
    bulk: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    permeability = parameter(0.5 / (U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    _rate = permeability * pores * protons / (midpoint + protons)
    export = flow(source=bulk, target=bath, rate=_rate * bulk, publish_total=True)
    recover = flow(source=bath, target=bulk, rate=_rate * bath, publish_total=True)


active = cell.stock(cytosol, "surface_aqp10_pores", U)
route = AcidSensitivePore(pores=active, protons=h_in, bulk=glycerol, bath=outside)
# Borrow AQP8 water mobility per pore, independent of glycerol gating.
osmotic = water.WaterExchange(
    channels=active, na_i=water.sodium_in, na_o=water.sodium_out,
    k_i=water.potassium_in, k_o=water.potassium_out, cl_i=water.chloride_in,
    cl_o=water.chloride_out, inside=water.inside, outside=water.outside,
).named("aqp10_water")
parts: tuple[Component, ...] = (
    route, osmotic,
    synthesis(active, 0 * U / T, source="Optional adipocyte surface pulse."),
    degradation(active, 0.1 / T, source="Borrow AQP3 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
