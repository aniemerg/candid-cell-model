"""R-HSA-399942 and PMID 16286926. Select PLXNA1 from the
alternative plexins. Resolve ligand-free NRP1-dependent FARP2
recruitment beside l01_sema3a direct capture. Ligand engagement
returns the same signaling site, releasing active FARP2. Assume
the poised GEF is inactive until released by this route.

Vary FARP2 at matched NRP1 and compare SEMA3B competition, CRMP2
priming and RAC1 activation. Each poised complex holds one of
each receptor set and a GEF. Held contains one nucleotide-free
RAC1 and one active GEF. Signal retains both receptors and ligand.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_sema3a import nrp1, plexin, ligand, site
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dock4 import Dock4Switch, inactive, rac, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PlexinPreassembly(Component):
    source = (
        "Assume joint encounter at 1/(U² T) as for SEMA3A direct "
        "capture and release in 2 T without ligand. Ligand-driven "
        "discharge at 1/(U T). One productive release per assembly."
    )
    nrp: Stock = reads_amount(U)
    plxn: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    cue: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activation = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=capture * nrp * plxn * gef,
                 per_cycle=[move(1, nrp, complex_), spend(1, plxn), spend(1, gef)])
    undo = cycle(rate=release * complex_,
                 per_cycle=[move(1, complex_, nrp), form(1, plxn), form(1, gef)])
    trigger = cycle(rate=activation * cue * complex_,
                    per_cycle=[move(1, complex_, signal), spend(1, cue), form(1, released)],
                    publish_extent=True)


free, poised, active, held = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("latent_farp2", "nrp1_plxna1_farp2", "released_farp2", "farp2_empty_rac1")
)
parts: tuple[Component, ...] = (
    PlexinPreassembly(nrp=nrp1, plxn=plexin, gef=free, complex_=poised, cue=ligand,
                      signal=site, released=active),
    Access(pool=free).named("free_farp2_access"),
    Access(pool=poised).named("plexin_farp2_access"),
    Access(pool=nrp1).named("nrp1_access"),
    Access(pool=ligand).named("sema3a_access"),
    Dock4Switch(enzyme=active, resting=inactive, bound=held, donor=gtp,
                released=gdp, active=rac).named("farp2_rac1_exchange"),
    synthesis(free, 0 * U / T, source="Optional neuronal FARP2 supply."),
    degradation(free, 0.1 / T, source="Match free DOCK4 10 T residence."),
    degradation(active, 0.1 / T, source="Assume same lifetime after release."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
