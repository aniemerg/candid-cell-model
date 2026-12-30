"""Competing destinations for a cytosolic IMP pulse.

R03 P20839 row 200372, GO:0003938, and Reactome R-HSA-73817.
Follow the guanine route to XMP only. The AMP route borrows the human
ADSS2 and ADSL reactions. Include new AMP in the adenylate balance and
include depletion of GTP in the existing nucleotide exchange comparison.
Water, protons and monovalent ion activation are implicit.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.bridge_supply import assemble_supply
from runs.contributions.l01_aspg import asp
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PurinePartition(Component):
    source = (
        "UniProt P20839 kinetics lists 46 micromolar Km for NAD+. Use "
        "saturable NAD dependence with assumed local 100 micromolar/U. "
        "Do not transfer that conversion to other pools. Assume unsaturated "
        "IMP. Guanylate feedback is in l10_impdh2. Match branch demands near unit substrates "
        "and enzyme, sharing IMP, aspartate and oxidized NAD above the "
        "illustrative 3/T access limit borrowed from LDH4."
    )
    dehydrogenase: Stock = reads_amount(U)
    synthetase: Stock = reads_amount(U)
    lyase: Stock = reads_amount(U)
    imp: Stock = reads_amount(U)
    xmp: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    asp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    fumarate: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    purines = share(imp, capacity=limit * imp, grant=proportional)
    redox = share(nad, capacity=limit * nad, grant=proportional)
    amino = share(asp, capacity=limit * asp, grant=proportional)
    half = parameter(0.46 * U)
    oxidation = parameter(0.73 / (U * T), nonnegative=True)
    condensation = parameter(0.5 / (U * U * U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(
        rate=oxidation * dehydrogenase * imp * nad / (half + nad),
        per_cycle=[spend(1, imp), spend(1, nad), form(1, xmp), form(1, nadh)],
        publish_extent=True,
    )
    commit = cycle(
        rate=condensation * synthetase * imp * asp * gtp,
        per_cycle=[spend(1, imp), spend(1, asp), spend(1, gtp), form(1, intermediate),
                   form(1, gdp), form(1, pi)], publish_extent=True,
    )
    split = cycle(
        rate=cleavage * lyase * intermediate,
        per_cycle=[spend(1, intermediate), form(1, amp), form(1, fumarate)],
        publish_extent=True,
    )


imp = cell.stock(cytosol, "imp", U)
xmp = cell.stock(cytosol, "xmp", U)
intermediate = cell.stock(cytosol, "adenylosuccinate", U)
fumarate = cell.stock(cytosol, "fumarate", U)
impdh1 = cell.stock(cytosol, "active_impdh1", U)
adss2 = cell.stock(cytosol, "active_adss2", U)
adsl = cell.stock(cytosol, "active_adsl", U)
partition = PurinePartition(
    dehydrogenase=impdh1, synthetase=adss2, lyase=adsl, imp=imp, xmp=xmp,
    nad=nad, nadh=nadh, asp=asp, gtp=gtp, gdp=gdp, pi=phosphate_c,
    intermediate=intermediate, amp=amp, fumarate=fumarate,
)
# l10_impdh2 keeps a second IMPDH1 unit GTP-closed at rest and retires it
# at the same rate. Supply both so that 1 U stays open at the default state.
parts: tuple[Component, ...] = (partition,) + tuple(
    rule for enzyme, units in ((impdh1, 2), (adss2, 1), (adsl, 1)) for rule in (
        synthesis(enzyme, units * 0.05 * U / T, source="Assume assembly and supply replace loss at 1 U open enzyme."),
        degradation(enzyme, 0.05 / T, source="Assume 20 T mean lifetime as for CAD."),
    )
)
# Supply IMP and aspartate (or generate aspartate via ASPG or ASPA).
start: dict[Stock, Quantity] = {
    imp: 0 * U, xmp: 0 * U, intermediate: 0 * U, fumarate: 0 * U,
    impdh1: 1 * U, adss2: 1 * U, adsl: 1 * U,
}


# Human ADSL, UniProtKB 2026_04 P30566. Release one free cytosolic chain per translation
# completion.
# UniProtKB P30566, RHEA:16853, reviewed subunit annotation.
# Count 4 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
adsl_assembly, expression_birth_adsl = assemble_supply(
    parts, "ADSL", adsl, cytosol, ((1, 1, 2), (2, 2, 4)),
    route="rapid", existing_message=True, shared=False,
    association=0.5 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="ADSL precursor loss is illustrative. UniProtKB P30566 supports the assembly.",
)
parts = expression_birth_adsl.parts
start.update(expression_birth_adsl.start)
