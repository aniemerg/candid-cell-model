"""THIK1 availability permits ER exit of a THIK2 subunit cohort.

Compare potassium redistribution and COPII occupancy with THIK1 absent
or available for pairing. Count one of each subunit in every dimer
state. Exclude channels made entirely of THIK1 from this tracer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l01_clic5 import IonPassage
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HeterodimerAssembly(Component):
    source = (
        "Q9HB15 PMID 25148687 heterologous tandem channels and "
        "physical association. THIK1 permits surface localization of "
        "THIK2. Assume stable free subunits during one pulse, negligible "
        "THIK2 homomer export, 1 T pairing at unit inputs and one coat "
        "slot per dimer with standard secretory transit."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=binding * first * second,
                 per_cycle=[move(1, first, dimer), spend(1, second)], publish_extent=True)


class ThikPassage(IonPassage):
    source = (
        "RHEA:29463 PMID 25148687 THIK1-THIK2 potassium current. "
        "Borrow CLIC5 0.05/(U T) effective permeability at zero voltage "
        "and equal volumes. Fold resting gating into this coefficient."
    )


first, second, dimer, loaded, outbound, golgi, surface = (
    cell.stock(cytosol, name, U) for name in
    ("er_thik1", "er_thik2", "er_thik1_thik2", "copii_thik_pair", "outbound_thik_pair",
     "golgi_thik_pair", "surface_thik_pair")
)
parts: tuple[Component, ...] = (
    HeterodimerAssembly(first=first, second=second, dimer=dimer),
    coat.Budding(cargo=dimer, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("thik_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("thik_delivery"),
    ThikPassage(channel=surface, inside=potassium_in, outside=potassium_out),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (first, second, dimer, loaded, outbound, golgi, surface)}
