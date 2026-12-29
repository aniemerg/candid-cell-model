"""Surface DMT1 competes with extracellular ceruloplasmin for Fe(II).

Count external Fe atoms and internal labile loads of two Fe as in l05_cp.
Compare ferric appearance and iron recovery while varying vanadyl at
fixed Fe input. VO(2+) is vanadium(IV) here. Keep its oxidation state
unchanged across transport. No direct NAD(P)H demand is assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_cp import ferrous
from runs.contributions.l09_ferritin import iron
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class DivalentUptake(Component):
    source = (
        "P49281 283265 and 283278 IDA. PMC3436370 human DMT1 in "
        "Xenopus oocytes at acidic pH favors ferrous over vanadyl uptake. "
        "Assume maintained proton drive and low internal tracer with "
        "both external ions sharing carrier occupancy. Choose a tenfold "
        "weight difference and a 1 U Fe half-saturation for sensitivity "
        "without fitting voltage-clamp currents."
    )
    carrier: Stock = reads_amount(U)
    fe: Stock = reads_amount(U)
    loads: Stock = reads_amount(U)
    vo_out: Stock = reads_amount(U)
    vo_in: Stock = reads_amount(U)
    weight = parameter(0.1, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(fe, capacity=ceiling * fe, grant=proportional)
    _scale = turnover * carrier / (half + fe + weight * vo_out)
    # Extent is in two-Fe accounting units. No paired translocation inferred.
    import_fe = cycle(
        rate=_scale * fe * 0.5,
        per_cycle=[spend(2, fe), form(1, loads)], publish_extent=True,
    )
    import_vo = flow(source=vo_out, target=vo_in, rate=_scale * weight * vo_out, publish_total=True)


active = cell.stock(cytosol, "surface_dmt1", U)
outside = cell.stock(cytosol, "vanadyl_outside", U)
inside = cell.stock(cytosol, "vanadyl", U)
entry = DivalentUptake(carrier=active, fe=ferrous, loads=iron, vo_out=outside, vo_in=inside)
supply = synthesis(active, 0.05 * U / T, source="Assume surface insertion supporting a unit pool.")
loss = degradation(active, 0.05 / T, source="Match illustrative mitoferrin lifetime of 20 T.")
parts: tuple[Component, ...] = (entry, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, outside: 0 * U, inside: 0 * U}
