"""NAA60-dependent delivery of PiT2 connects bath phosphate to the Na pump.

PMID 38480682 reports in vitro SLC20A2 acetylation and reduced surface
SLC20A2 and Pi uptake in cells lacking NAA60. Model a delivery advantage
as one possible explanation. Allow basal delivery of untreated transporter.
Merge the two surface cohorts assuming equal transport per carrier.
Represent the cytosolic Golgi face and plasma membrane as in l10_nak.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l01_naa80 import coa, donor
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_nak import sodium_in, sodium_out, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Pit2Export(Component):
    source = (
        "Q9H7X0 RHEA:50604, proton buffered. Lump acetylation and rapid "
        "delivery at NAA80's assumed 1/T at unit enzyme and acetyl-CoA. "
        "Assume basal export on the 10 T surface lifetime scale."
    )
    enzyme: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    slow = parameter(0.1 / T, nonnegative=True)
    deliver = cycle(rate=k * enzyme * acetyl * cargo,
                    per_cycle=[move(1, cargo, surface), spend(1, acetyl), form(1, spent)],
                    publish_extent=True)
    basal = flow(source=cargo, target=surface, rate=slow * cargo)


class Pit2Import(Component):
    source = (
        "PMC10097972, 2 Na per monovalent Pi. Use 0.3 mM midpoint of "
        "reported 0.1-0.5 mM PiT range with l08_napi2a's 1 mM/U. Borrow "
        "l08_napi2c turnover and Na midpoint. Assume inward drive and "
        "buffered protonation. Omit voltage dependence."
    )
    surface: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside_na: Stock = reads_amount(U)
    inside_na: Stock = reads_amount(U)
    turnover = parameter(0.4 / T, nonnegative=True)
    midpoint = parameter(0.3 * U, within=(0.001, 1000))
    uptake = cycle(
        rate=turnover * surface * bath / (bath + midpoint) * outside_na / (outside_na + 3 * U),
        per_cycle=[move(1, bath, inside), move(2, outside_na, inside_na)], publish_extent=True,
    )


enzyme = cell.stock(cytosol, "golgi_naa60", U)
cargo = cell.stock(cytosol, "golgi_slc20a2", U)
surface = cell.stock(cytosol, "surface_slc20a2", U)
parts: tuple[Component, ...] = (
    Pit2Export(enzyme=enzyme, cargo=cargo, surface=surface, acetyl=donor, spent=coa),
    Pit2Import(surface=surface, bath=phosphate, inside=phosphate_c,
               outside_na=sodium_out, inside_na=sodium_in),
    RemodelerAccess(pool=cargo).named("slc20a2_golgi_access"),
    synthesis(enzyme, 0.05 * U / T, source="Assume delivery at NAA80 scale."),
    degradation(enzyme, 0.05 / T, source="Borrow NAA80 20 T lifetime."),
    synthesis(cargo, 0.02 * U / T, source="Assume input supporting at most 0.2 U steady surface."),
    degradation(cargo, 0.1 / T, source="Assume disposal competes equally with basal delivery."),
    degradation(surface, 0.1 / T, source="Borrow NaPi-IIc surface lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, cargo: 0.1 * U, surface: 0 * U}
