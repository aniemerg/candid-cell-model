"""LGR-independent RSPO3 pulse at a heparan-sulfate-bearing surface.
Start with RNF43 available before this incremental pulse. Count free,
captured and internal RNF43 plus free turnover. Compare WNT3A-FZD-LRP6
tagging without assuming RSPO3 contact with LRP6 or Wnt-independent output.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_rnf43 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpondinWithdrawal(Component):
    source = (
        "eLife 54469 Fig 3 human HAP1 cells including LGR4/5/6-deficient "
        "cells. RSPO3 promotes RNF43 internalization via HSPG engagement. "
        "Assume one HS site per ligand and ligase, no tagging of Frizzled "
        "by captured ligase. Borrow l09_znrf3 unit-input encounter and "
        "1/T withdrawal. Assume 2 T dissociation time. Retain the whole "
        "complex internally over the pulse, before lysosomal processing."
    )
    ligand: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=recruitment * ligand * site * ligase,
                 per_cycle=[move(1, ligase, captured), spend(1, ligand), spend(1, site)])
    detach = cycle(rate=off * captured,
                   per_cycle=[move(1, captured, ligase), form(1, ligand), form(1, site)])
    enter = flow(source=captured, target=internal, rate=uptake * captured, publish_total=True)


outside, sites, captured, internal = (
    cell.stock(cytosol, name, U) for name in (
        "external_rspo3", "surface_rspo3_hs_sites", "rspo3_hspg_rnf43", "internal_rspo3_hspg_rnf43",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=active).named("surface_rnf43_access"),
    Access(pool=captured).named("rspo3_rnf43_access"),
    SpondinWithdrawal(ligand=outside, site=sites, ligase=active, captured=captured, internal=internal),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (outside, sites, captured, internal)}
