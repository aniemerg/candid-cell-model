"""Replace the matched GCP4/5/accessory input with resolved chains
and one accessory set. Leave preassembled GCP6 complements absent.
Compare BRSK1 and NME7 allocation across GCP5 inputs at fixed WBP11.
Each core holds two GCP4, one GCP5 and one translated GCP6. Five
small complexes contribute ten gamma chains, four additional chains
complete the fourteen released as ring-associated gamma equivalents.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_wbp11 import gcp6
from runs.contributions.l05_brsk1 import gamma
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tubg1 import gamma as soluble, small
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GcpSpokes(Component):
    source = (
        "Q96RT8 PMID 32317396, stable 2:1:1 GCP4/5/6 subcomplex "
        "independent of gamma-TuSC. Human structure PMID 38609661. "
        "Assume cooperative assembly at 1/(U² T) in set equivalents, "
        "then lump accessory and four gamma reservations at 1/(U² T) "
        "as in l12_tubg1. Capture five small complexes at 1/(U T) "
        "in ring equivalents. Ignore dissociation over this pulse."
    )
    four: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    accessory: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    tusc: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    finish = parameter(1 / (U * T), nonnegative=True)
    build = cycle(rate=assembly * (four / 2) * five * six,
                  per_cycle=[spend(2, four), spend(1, five), spend(1, six), form(1, core)])
    load = cycle(rate=assembly * core * accessory * (chain / 4),
                 per_cycle=[move(1, core, loaded), spend(1, accessory), spend(4, chain)])
    join = cycle(rate=finish * loaded * (tusc / 5),
                 per_cycle=[spend(1, loaded), spend(5, tusc), form(14, assembled)], publish_extent=True)


four, five, core, accessory, loaded = states = tuple(cell.stock(cytosol, name, U) for name in
    ("free_tubgcp4", "free_tubgcp5", "gcp4_5_4_6", "turc_accessory_set", "tubg1_gcp4_5_4_6_set"))
parts: tuple[Component, ...] = (
    Access(pool=gcp6).named("free_gcp6_access"),
    GcpSpokes(four=four, five=five, six=gcp6, core=core, accessory=accessory,
              chain=soluble, loaded=loaded, tusc=small, assembled=gamma),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
