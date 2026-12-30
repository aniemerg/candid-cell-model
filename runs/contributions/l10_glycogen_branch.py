"""MAR05398. GYG1-G9 from l11_gyg1 takes two further UDP-glucose
units before branching. Follow one short donor chain in a pre-existing
granule with available internal acceptors. Track G4G7 as the paired
donor remnant and transferred branch, without implying a particular
branch topology. Three G1P enter PGM1. The now exposed four-residue
limit branch joins AGL and the separate G4 core stays on glycogenin.
Count 11 = 3 G1P + 4 core + 4 branch before AGL. No free glucose
until AGL hydrolyzes the remaining stub.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l05_ppp1r3e import form_a, g1p
from runs.contributions.l10_agl import branch
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_gys1 import inhibited, g6p
from runs.contributions.l10_glycogen import complex_gys1, udp, udp_glucose
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_gyg1 import primed, extended
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AllostericPrimerGrowth(Component):
    source = (
        "R-HSA-3322001. Apply l10_gys1 Glc6P rescue to the same "
        "short primer cohort as l11_gyg1. Assume phosphorylated GYS1 "
        "can use each length from G8 to G10 with a 10 U activation "
        "midpoint (1 mM from doi:10.1038/s41594-022-00799-3 range "
        "at 100 µM/U) and same limiting slope as free active GYS1. "
        "Assume low end load. No Glc6P consumption. Compare GBE1 "
        "arrival at fixed AMPK activity. Three UDP per G8 to G11."
    )
    marked: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    eight: Stock = reads_amount(U)
    nine: Stock = reads_amount(U)
    ten: Stock = reads_amount(U)
    eleven: Stock = reads_amount(U)
    half = parameter(10 * U, within=(0.001, 1000))
    rate = parameter(0.5 / (U * U * T), nonnegative=True)
    _extension = rate * marked * donor * activator / (half + activator)
    add9 = cycle(rate=_extension * eight, per_cycle=[move(1, eight, nine), move(1, donor, udp)])
    add10 = cycle(rate=_extension * nine, per_cycle=[move(1, nine, ten), move(1, donor, udp)])
    add11 = cycle(rate=_extension * ten, per_cycle=[move(1, ten, eleven), move(1, donor, udp)],
                  publish_extent=True)


class PrimerBranch(Component):
    source = (
        "NCBI Bookshelf NBK539802, choose seven of eleven residues "
        "for GBE1 transfer. Assume 1/(U T) branch formation and "
        "dilute GYS1 0.5/(U T) per accessible end at 1 U synthase "
        "as in l10_glycogen. Reuse phosphorylase a form, assuming "
        "1/T at unit Pi and enzyme per end and negligible competition "
        "from this small primer cohort. Buffer protons."
    )
    gbe: Stock = reads_amount(U)
    synthase: Stock = reads_amount(U)
    phosphorylase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    nine: Stock = reads_amount(U)
    ten: Stock = reads_amount(U)
    eleven: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    limit: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    extend = parameter(0.5 / (U * U * T), nonnegative=True)
    branching = parameter(1 / (U * T), nonnegative=True)
    cut = parameter(1 / (U * U * T), nonnegative=True)
    _lengthen = extend * synthase * donor
    _shorten = cut * phosphorylase * pi
    add10 = cycle(rate=_lengthen * nine, per_cycle=[move(1, nine, ten), move(1, donor, udp)])
    add11 = cycle(rate=_lengthen * ten, per_cycle=[move(1, ten, eleven), move(1, donor, udp)])
    transfer = cycle(rate=branching * gbe * eleven, per_cycle=[move(1, eleven, seven)], publish_extent=True)
    trim7 = cycle(rate=_shorten * seven, per_cycle=[move(1, seven, six), move(1, pi, product)])
    trim6 = cycle(rate=_shorten * six, per_cycle=[move(1, six, five), move(1, pi, product)])
    trim5 = cycle(rate=_shorten * five, per_cycle=[
        move(1, five, core), form(1, limit), move(1, pi, product)], publish_extent=True)


active = cell.stock(cytosol, "active_gbe1", U)
ten, eleven, seven, six, five, core = stages = tuple(
    cell.stock(cytosol, "gyg1_" + s, U) for s in ("g10", "g11", "g4g7", "g4g6", "g4g5", "g4")
)
reaction = PrimerBranch(gbe=active, synthase=complex_gys1, phosphorylase=form_a,
                        donor=udp_glucose, udp=udp, nine=extended, ten=ten, eleven=eleven,
                        seven=seven, six=six, five=five, core=core, limit=branch, pi=phosphate_c,
                        product=g1p)
parts: tuple[Component, ...] = (
    reaction,
    AllostericPrimerGrowth(marked=inhibited, activator=g6p, donor=udp_glucose, udp=udp,
                           eight=primed, nine=extended, ten=ten, eleven=eleven),
    *(Access(pool=site).named(f"gyg1_g{length}_access")
      for length, site in ((8, primed), (9, extended), (10, ten))),
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, **{s: 0 * U for s in stages}}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_gbe1 = measured_lifetime("GBE1", active)
parts = life_gbe1.renew(parts)
start.update(life_gbe1.start)
