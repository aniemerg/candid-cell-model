"""Conditional nuclear UTY oxidation of K27me3 through K27me2.

O14607 RHEA:60224 and PMID 24798337. Human UTY turned over K27
peptides with weaker substrate recognition than KDM6A/B. Include only
when UTY expression and access are assumed. Treat the pooled terminal
signal as trimethyl in this scenario, as in the final AEBP2 transfer.
Other PRC2 inputs and KDM6A still have unresolved methyl balances.
No assumption that peptide activity predicts endogenous flux.

Move 0.5 U from unmarked to marked at matched KDM6A. Compare 0 and
0.5 U UTY for CDYL2 recruitment and me2 recycling by AEBP2. Unlike
lumped KDM6A, both UTY steps retain a modified site. Each step uses
one O2 and one 2-oxoglutarate, yielding succinate, CO2 and formaldehyde.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions import l03_bbox1 as carbon
from runs.contributions.l07_aebp2 import me1, me2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_maoa import oxygen
from runs.nuclear_inventory import cell, marked, nucleus


class UtyOxidation(Component):
    source = (
        "PMID 24798337. Assume 10 U mark midpoint (tenfold the KDM3B "
        "reference) for weaker recognition, 0.3/T maximum from KDM6A "
        "unit scale, 1 U cosubstrate midpoints and rapid exchange. "
        "Buffered Fe(II). Equal me3 and me2 encounter weights assumed."
    )
    enzyme: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.3 / T, nonnegative=True)
    half = parameter(10 * U, within=(0.001, 1000))
    _scale = (activity * enzyme / (half + tri + di)
              * keto / (1 * U + keto) * oxygen / (1 * U + oxygen))
    first = cycle(rate=_scale * tri,
                  per_cycle=[move(1, tri, di), move(1, keto, succinate),
                             spend(1, oxygen), form(1, gas), form(1, released)],
                  publish_extent=True)
    second = cycle(rate=_scale * di,
                   per_cycle=[move(1, di, mono), move(1, keto, succinate),
                              spend(1, oxygen), form(1, gas), form(1, released)],
                   publish_extent=True)


active = cell.stock(nucleus, "active_uty", U)
released = cell.stock(nucleus, "uty_formaldehyde", U)
start: dict[Stock, Quantity] = {active: 0 * U, released: 0 * U}
parts: tuple[Component, ...] = (
    UtyOxidation(enzyme=active, tri=marked, di=me2, mono=me1, oxygen=oxygen,
                 keto=carbon.keto, succinate=carbon.succinate, gas=carbon.gas, released=released),
    RemodelerAccess(pool=marked).named("k27_terminal_access"),
    RemodelerAccess(pool=me2).named("k27_dimethyl_access"),
    pt.synthesis(active, 0 * U / T, source="Optional UTY-positive context."),
    pt.degradation(active, 0.25 / T, source="Borrow KDM6A illustrative 4 T lifetime."),
)
