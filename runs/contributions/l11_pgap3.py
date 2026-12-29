"""Remodel the PIGK-delivered Golgi GPI cohort before surface arrival.

For a matched sn-2 oleoyl cohort compare SCD5 use of stearoyl-CoA.
One original unsaturated chain is released per lyso intermediate and
one stearoyl donor consumed per restored anchor. Count each protein
through Golgi arrival, lyso, remodeled and surface states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_lipe import oleate
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_pigk import arrived
from runs.contributions.l06_scd5 import stearoyl
from runs.contributions.l11_copii import SurfaceDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AnchorRemodeling(Component):
    source = (
        "Q96FM1 RHEA:83847 PMID 17021251 and PMC4689344 mammalian "
        "GPI remodeling. Assume prior inositol deacylation as part of "
        "permissive ER processing and one sn-2 oleate. PGAP2 denotes "
        "competent reacylation machinery, not assignment of its catalytic "
        "subunit. Lump Golgi acyl donor access into transfer. Borrow "
        "PGAP5 1/T at unit inputs for each step, water and H+ buffered."
    )
    hydrolase: Stock = reads_amount(U)
    machinery: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    remove = cycle(rate=hydrolysis * hydrolase * cargo,
                   per_cycle=[move(1, cargo, lyso), form(1, acid)], publish_extent=True)
    replace = cycle(rate=transfer * machinery * lyso * donor,
                    per_cycle=[move(1, lyso, mature), move(1, donor, released)], publish_extent=True)


hydrolase, machinery, lyso, mature, surface = (
    cell.stock(cytosol, name, U) for name in
    ("golgi_pgap3", "golgi_pgap2_machinery", "golgi_lyso_gpi_protein",
     "golgi_stearoyl_gpi_protein", "surface_stearoyl_gpi_protein")
)
parts: tuple[Component, ...] = (
    AnchorRemodeling(hydrolase=hydrolase, machinery=machinery, cargo=arrived, lyso=lyso,
                     acid=oleate, donor=stearoyl, released=coa, mature=mature),
    SurfaceDelivery(arrived=mature, exposed=surface).named("remodeled_gpi_exit"),
    *(part for protein in (hydrolase, machinery) for part in (
        synthesis(protein, 0 * U / T, source="Optional matched GPI remodeling cohort."),
        degradation(protein, 0.05 / T, source="Borrow GPAT3 20 T lipid enzyme scale."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (hydrolase, machinery, lyso, mature, surface)}
