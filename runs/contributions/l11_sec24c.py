"""Compare extracellular serotonin, HTR4 occupancy and MAOA substrate
with finite SERT export. SEC24C competes for Q sets with SEC24D.
One SAR1A-GTP, coat and adaptor per loaded cargo, one GTP hydrolyzed
at release. Count receptor-bound serotonin when balancing reuptake.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l11_sec24d as d, l10_nak as ions
from runs.contributions.l01_htr3a import agonist
from runs.contributions.l06_slc6a14 import chloride_out
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import serotonin
from runs.contributions.l11_copii import SurfaceDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CSorting(d.QSetSorting):
    source = (
        "PMID 27413010 preassembled Q set and PMID 21454670 SEC24C "
        "dependence of SERT exit. Assume either cargo can use one "
        "compatible coat slot at the SEC24D rates, 0.9/T capture at "
        "unit partners and 1.6/T uncoating. Lump transit to Golgi with "
        "release, 2 T surface dispatch. Keep SEC24C stable."
    )


class SerotoninUptake(Component):
    source = (
        "PMID 42636362 human SERT chloride cofactor model. Select one "
        "Na and one serotonin inward per K outward with external "
        "chloride permissive and no net chloride transfer. Assume fixed "
        "inward drive, unit ion midpoints and one turnover/T as for "
        "carrier traffic. Use HTR4 3 U reference for ligand scale, "
        "not measured Km. No voltage or uncoupled leak."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    k_o: Stock = reads_amount(U)
    k_i: Stock = reads_amount(U)
    chloride: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transport = cycle(rate=turnover * carrier * outside / (3 * U + outside)
                      * na_o / (1 * U + na_o) * k_i / (1 * U + k_i) * chloride / (1 * U + chloride),
                      per_cycle=[move(1, outside, inside), move(1, na_o, na_i), move(1, k_i, k_o)],
                      publish_extent=True)


adaptor, qload, er, loaded, golgi, surface = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_sec24c", "copii_sec24c_sar1a_qset", "er_slc6a4",
        "copii_sec24c_sar1a_slc6a4", "golgi_slc6a4", "surface_slc6a4",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=adaptor).named("sec24c_cargo_choice"),
    Access(pool=d.er).named("qset_paralog_choice"),
    *(CSorting(adaptor=adaptor, coat=d.free, active=d.active, resting=d.resting, er=cargo,
               loaded=held, accessible=target, pi=ions.phosphate_c).named(label)
      for cargo, held, target, label in ((d.er, qload, d.q, "sec24c_qset"), (er, loaded, golgi, "sec24c_sert"))),
    SurfaceDelivery(arrived=golgi, exposed=surface).named("sert_delivery"),
    SerotoninUptake(carrier=surface, outside=agonist, inside=serotonin, na_o=ions.sodium_out,
                    na_i=ions.sodium_in, k_o=ions.potassium_out, k_i=ions.potassium_in, chloride=chloride_out),
    degradation(surface, 0.1 / T, source="Assume 10 T surface lifetime after ER cargo supply."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
