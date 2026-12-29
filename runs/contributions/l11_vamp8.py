"""Optional acinar pulse. Count VAMP8 through loaded granule, cis,
surface, PICALM complexes and recovered SNARE. One granule equivalent
of amylase appears outside per fusion. Compare STX4 pairing with and
without NSF reset at equal initial granules.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_aak1 import neck, bud, amph, dynamin, membrane
from runs.contributions.l11_cog import nsf
from runs.contributions.l11_gapvd1 import coated
from runs.contributions.l11_kiaa0319 import DirectSelection
from runs.contributions.l11_picalm import free
from runs.contributions.l11_snap23 import pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AcinarFusion(Component):
    source = (
        "R-HSA-376364. PMID 17215514 mouse salivary secretion, assume "
        "human VAMP8 uses STX4/SNAP23 for regulated amylase release. "
        "One effective set per granule. Borrow l11_ston2 calcium gate "
        "and NSF rate, implicit alpha-SNAP, one pooled ATP per reset "
        "and immediate target re-pairing. PMID 22118466 CALM recognition "
        "of free VAMP8. Borrow l11_picalm encounter and recovery scales "
        "for this epithelium. End at internal free VAMP8 before reloading."
    )
    loaded: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    choice = share(bound, capacity=limit * bound, grant=proportional)
    fuse = cycle(rate=encounter * loaded * target * signal / (1 * U + signal),
                 per_cycle=[move(1, loaded, secreted), move(1, target, cis)], publish_extent=True)
    separate = cycle(rate=reset * enzyme * cis * atp,
                     per_cycle=[move(1, cis, surface), form(1, target), move(1, atp, adp), form(1, pi)])
    bind = cycle(rate=encounter * adaptor * surface, per_cycle=[move(1, surface, bound), spend(1, adaptor)])
    escape = cycle(rate=0.5 * release * bound, per_cycle=[move(1, bound, surface), form(1, adaptor)])
    recover = cycle(rate=release * internal, per_cycle=[move(1, internal, recycled), form(1, adaptor)])


loaded, outside, cis, surface, bound, captured, entered, recycled = (
    cell.stock(cytosol, name, U) for name in (
        "vamp8_amylase_granule", "salivary_amylase_outside", "cis_vamp8_snap23_stx4",
        "surface_vamp8", "picalm_vamp8", "picalm_vamp8_neck", "internal_picalm_vamp8", "recycled_vamp8",
    )
)
parts: tuple[Component, ...] = (
    AcinarFusion(loaded=loaded, target=pair, secreted=outside, signal=calcium, cis=cis, enzyme=nsf,
                 atp=atp_c, adp=adp_c, pi=phosphate_c, surface=surface, adaptor=free, bound=bound,
                 internal=entered, recycled=recycled),
    DirectSelection(surface=bound, pit=neck, captured=captured, internal=entered, membrane=bud,
                    patch=coated, epsin=membrane, coat=lattice, adaptor=amph, team=dynamin,
                    donor=gtp, released=gdp, pi=phosphate_c).named("vamp8_entry"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (loaded, outside, cis, surface, bound, captured, entered, recycled)}
