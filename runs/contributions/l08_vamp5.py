"""A finite multivesicular-body cargo pulse with repeated surface fusion.

O95183 GO:0030659 and GO:0005886. PMID 37704453 found VAMP5 association
with SNAP47 and STX1 or STX4 in exosome release, including polarized MDCK
cells. Follow the STX4 branch only. Count one release event equivalent
per MVB cargo U, without inferring the number of released particles.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_cog import nsf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MvbFusion(Component):
    source = (
        "One effective VAMP5, SNAP47 and STX4 unit per cis complex. Assume "
        "specific pools separate from the generic exocyst route. Borrow the "
        "l11_cog pairing rate scale at unit SNAP47 and STX4 and the NSF "
        "cost of one ATP equivalent per reset (PMID 25814585, in vitro). "
        "Reset includes rapid VAMP5 return. Hold protein totals fixed."
    )
    cargo: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    vamp: Stock = reads_amount(U)
    snap: Stock = reads_amount(U)
    syntaxin: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pairing = parameter(2 / (U * U * U * T), nonnegative=True)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    fuse = cycle(
        rate=pairing * cargo * vamp * snap * syntaxin,
        per_cycle=[move(1, cargo, released), spend(1, vamp), spend(1, snap),
                   spend(1, syntaxin), form(1, cis)],
        publish_extent=True,
    )
    reset = cycle(
        rate=turnover * enzyme * cis * atp,
        per_cycle=[move(1, atp, adp), spend(1, cis), form(1, vamp), form(1, snap), form(1, syntaxin)],
        publish_extent=True,
    )


cargo = cell.stock(cytosol, "mvb_release_cargo", U)
released = cell.stock(cytosol, "extracellular_exosome_cargo", U)
vamp = cell.stock(cytosol, "mvb_vamp5", U)
snap = cell.stock(cytosol, "surface_snap47", U)
syntaxin = cell.stock(cytosol, "surface_stx4", U)
cis = cell.stock(cytosol, "vamp5_snap47_stx4_cis", U)
fusion = MvbFusion(cargo=cargo, released=released, vamp=vamp, snap=snap,
                   syntaxin=syntaxin, cis=cis, enzyme=nsf, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (fusion,)
# Add 1 U cargo. Beyond 0.25 U release VAMP5 must recycle. Each free
# partner plus cis conserves its starting supply independently.
start: dict[Stock, Quantity] = {
    cargo: 0 * U, released: 0 * U, vamp: 0.25 * U, snap: 1 * U, syntaxin: 1 * U, cis: 0 * U,
}
