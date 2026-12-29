"""R-HSA-9768533, PMID 11912130 supports SNAI2 recognition at
CDH1. PMID 18331720 supports AJUBA-family corepression in Xenopus
development. Transfer that requirement to this optional developmental
footprint and assume the same joint occupancy as SNAI1. Count one
site, SNAI2 and shared AJUBA per silent unit. No second RNA flux.

At fixed available AJUBA compare its partition with SNAI1 and follow
CDH1 RNA export across SNAI2 supply. Equal binding coefficients are
illustrative, without inferring paralog preference.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l01_ajuba as snail
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


factor = cell.stock(nucleus, "competent_snai2", U)
silent = cell.stock(nucleus, "cdh1_snai2_ajuba", U)
parts: tuple[Component, ...] = (
    snail.SnailCorepression(factor=factor, corepressor=snail.corepressor, promoter=snail.vacant,
                            silent=silent, opened=snail.ac.opened, closed=snail.ac.closed).named("snai2_cdh1"),
    Access(pool=snail.corepressor).named("ajuba_access"),
    Access(pool=factor).named("snai2_access"),
    synthesis(factor, 0 * U / T, source="Optional nuclear SNAI2 arrival."),
    degradation(factor, 0.1 / T, source="Assume free lifetime five times promoter residence."),
)
start: dict[Stock, Quantity] = {factor: 0 * U, silent: 0 * U}
