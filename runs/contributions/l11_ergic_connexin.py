"""Mixed connexons consume Cx26 before homomeric assembly.

At fixed folded Cx26 compare neighboring cAMP and exocyst demand
across Cx32 pulses. Count homomers as six Cx26 and mixed forms as
three each. Stop mixed carriers before docking or permeability.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l11_copii as coat, l11_exocyst as ex
from runs.contributions.l01_gjb2 import incoming
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EarlyConnexons(Component):
    source = (
        "Reactome R-HSA-190687 PMID 10646523. Use curated illustrative "
        "3:3 GJB1:GJB2 at ERGIC alongside Cx26 homomers. Assume dense "
        "patches, rapid completion, continuous chain units and 0.5/T "
        "homomer recruitment as for GJA1. At 3 U each partner use equal "
        "Cx26 demand for mixed assembly. Assume 2/T Cx26 access and "
        "Cx26-like 2 T transit. Hepatocyte GJB1 copies and ~33 h half-life "
        "lack compartment and T mapping. Treat short pulse as stable."
    )
    cx26: Stock = reads_amount(U)
    cx32: Stock = reads_amount(U)
    pure: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    outbound: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(cx26, capacity=limit * cx26, grant=proportional)
    packing = parameter(0.5 / T, nonnegative=True)
    encounter = parameter((0.5 / 9) / (U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=packing * cx26 / 6,
                     per_cycle=[spend(6, cx26), form(1, pure)], publish_extent=True)
    combine = cycle(rate=encounter * cx26 * cx32,
                    per_cycle=[spend(3, cx26), spend(3, cx32), form(1, mixed)], publish_extent=True)
    deliver = flow(source=mixed, target=outbound, rate=transit * mixed)


def export_chain(name):
    states = tuple(cell.stock(cytosol, stage + name, U) for stage in
                   ("folded_er_", "copii_loaded_", "golgi_bound_", "ergic_monomer_"))
    er, loaded, outbound, arrived = states
    return states, coat.Budding(cargo=er, capacity=coat.free, loaded=loaded,
                                outbound=outbound, arrived=arrived).named(name + "_ergic_export")


beta1, export1 = export_chain("gjb1")
beta2, export2 = export_chain("gjb2")
mixed, mobile, held, surface = (
    cell.stock(cytosol, stage + "_mixed_gjb1_gjb2", U) for stage in ("ergic", "mobile", "held", "surface")
)
parts: tuple[Component, ...] = (
    export1, export2,
    EarlyConnexons(cx26=beta2[-1], cx32=beta1[-1], pure=incoming, mixed=mixed, outbound=mobile),
    ex.Exocyst(mobile=mobile, free=ex.free, bound=held, membrane=surface,
               ready=ex.ready, cis=ex.cis).named("mixed_gjb1_gjb2_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*beta1, *beta2, mixed, mobile, held, surface)}
