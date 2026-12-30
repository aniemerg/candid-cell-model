"""Trace one neutral glycan terminus into cytosolic hexosamine salvage.

R03 CPX-686 Description, GO:0043202 and P07686(2). Select soluble neutral
substrate with one terminal beta-GlcNAc. Count both the remaining chains
and the detached sugars so a single cut never becomes complete digestion.
Assume pseudo-first-order export with unsaturated transport and no return.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Trimming(Component):
    source = "CPX-686 EC 3.2.1.52. Assume excess water and permissive lumen acidity."
    dimer: Stock = reads_amount(U)
    glycan: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    cut = cycle(rate=activity * dimer * glycan,
                per_cycle=[spend(1, glycan), form(1, remainder), form(1, lumen)],
                publish_extent=True)
    export = flow(source=lumen, target=sugar, rate=transfer * lumen)


class Salvage(Component):
    source = (
        "Human pancreatic cell isotope tracing, doi:10.7554/eLife.62644, "
        "supports NAGK-dependent salvage. Lysosomal origin here is a "
        "hypothesis. Stop at GlcNAc-6-P, before UDP donor synthesis."
    )
    kinase: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    trap = cycle(rate=activity * kinase * sugar * atp,
                 per_cycle=[spend(1, sugar), spend(1, atp), form(1, phosphate), form(1, adp)],
                 publish_extent=True)


dimer = cell.stock(lysosome, "active_hexb_dimer", U)
glycan = cell.stock(lysosome, "neutral_beta_glcnac_chains", U)
remainder = cell.stock(lysosome, "hexb_trimmed_chains", U)
lumen = cell.stock(lysosome, "released_glcnac", U)
sugar = cell.stock(cytosol, "free_glcnac", U)
kinase = cell.stock(cytosol, "active_nagk", U)
phosphate = cell.stock(cytosol, "glcnac_6p", U)
trim = Trimming(dimer=dimer, glycan=glycan, remainder=remainder, lumen=lumen, sugar=sugar).named("hexb_trimming")
salvage = Salvage(kinase=kinase, sugar=sugar, phosphate=phosphate, atp=atp_c, adp=adp_c)
# Assumed low-load laws give 1 U/T at unit reactants, resolving three
# stages over 4 T. Assembly and delivery balance loss on a slower scale.
# The neutral chain is trimmed here by the HEXB dimer and, since
# R-HSA-1638053 was wired, by the HEXA heterodimer in l10_hexa_keratan, so the
# pool is contested and needs the one policy it lacked. It lives here, where
# the stock is declared. No import of that module is added, so nothing points
# back into it.
parts: tuple[Component, ...] = (
    trim, salvage, Access(pool=glycan).named("neutral_glcnac_chain_access"),
    *(synthesis(s, 0.1 * U / T, source="Illustrative supply maintaining 1 U.")
      for s in (dimer, kinase)),
    *(degradation(s, 0.1 / T, source="Assume a 10 T mean lifetime.") for s in (dimer, kinase)),
)
# Supply a positive glycan pulse to compare free sugar and ATP demand with
# trim.activity off. No added neutral chains in the reference trajectory.
start: dict[Stock, Quantity] = {
    dimer: 1 * U, kinase: 1 * U, glycan: 0 * U, remainder: 0 * U,
    lumen: 0 * U, sugar: 0 * U, phosphate: 0 * U,
}

parts = (*parts, *shared_draws(lumen))
