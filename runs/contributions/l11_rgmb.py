"""At fixed BMP2 vary surface GPI-anchored RGMB. Compare neogenin
availability and SMAD1 marking. Each bridge holds one BMP2 dimer
and two NEO1-RGMB units. Count free pairs and bridged units separately.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_neo1 import neo, bmp2, free, bound
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Precontact(SkaPairing):
    source = (
        "Q6NW40 PMC4456160 RGMB bridges BMP2 and neogenin. Resolve "
        "one effective NEO1-RGMB contact before dimer capture. Borrow "
        "HJV 1/(U T) encounter, 1/T release. Stable surface pulse."
    )


class DimerPresentation(Component):
    source = (
        "PMC4456160 BMP2-RGMB-NEO1 ectodomain structure and overlap "
        "with type I binding. Assume two pairs per BMP2 dimer. Resolve "
        "competitive release to a nearby receptor ensemble without "
        "simultaneous occupancy. Lump local handoff and any intervening "
        "traffic. Borrow HJV 1/(U² T) encounter and BMP2 capture and "
        "escape scales 1/(U T) and 1/T."
    )
    pair: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * pair * pair * ligand,
                 per_cycle=[move(1, ligand, bridge), spend(2, pair)])
    abort = cycle(rate=escape * bridge, per_cycle=[move(1, bridge, ligand), form(2, pair)])
    handoff = cycle(rate=transfer * bridge * receptor,
                    per_cycle=[move(1, receptor, active), spend(1, bridge), form(2, pair)],
                    publish_extent=True)


rgmb, pair, bridge = (cell.stock(cytosol, name, U) for name in (
    "surface_rgmb", "neo1_rgmb", "bmp2_two_neo1_rgmb"))
parts: tuple[Component, ...] = (
    Precontact(first=neo, second=rgmb, pair=pair, off=1 / T),
    DimerPresentation(pair=pair, ligand=bmp2, bridge=bridge, receptor=free, active=bound).named("rgmb_dimerpresentation"),
    Access(pool=pair).named("rgmb_pair_access"),
    Access(pool=bridge).named("rgmb_bridge_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (rgmb, pair, bridge)}
