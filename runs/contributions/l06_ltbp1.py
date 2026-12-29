"""Compare fibrillin exposure to integrins at matched furin supply
with a finite LTBP1 large latent complex pulse. Count FBN1 only in
the mature chain, predeposition complex and existing matrix states.
Stored counts latent cargo alone. No TGF-beta activation inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_fbn1 import mature, sites
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LatentDeposition(Component):
    source = (
        "R-HSA-2328033 PMID 10646116, PMC2923573 human fibroblast "
        "and retinal epithelial microfibril deposition. Select one "
        "LTBP1:LAP:TGF-beta1 latent complex per accessible FBN1 amino "
        "terminus. Assume association after processing at 1/(U T), "
        "2 T escape and 2 T incorporation as in l05_fbn1. This "
        "additional capture delays release into matrix without masking "
        "the separate integrin site. Assume stable deposited cargo."
    )
    chain: Stock = reads_amount(U)
    latent: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    entry = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=bind * chain * latent, per_cycle=[move(1, chain, bound), spend(1, latent)])
    leave = cycle(rate=off * bound, per_cycle=[move(1, bound, chain), form(1, latent)])
    deposit = cycle(rate=entry * bound, per_cycle=[move(1, bound, exposed), form(1, stored)], publish_extent=True)


latent, bound, stored = (cell.stock(cytosol, name, U) for name in (
    "external_ltbp1_lap_tgfb1", "fbn1_ltbp1_lap_tgfb1", "matrix_ltbp1_lap_tgfb1",
))
parts: tuple[Component, ...] = (
    Access(pool=mature).named("soluble_mature_fbn1_access"),
    Access(pool=bound).named("fbn1_ltbp1_access"),
    LatentDeposition(chain=mature, latent=latent, bound=bound, exposed=sites, stored=stored),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (latent, bound, stored)}
