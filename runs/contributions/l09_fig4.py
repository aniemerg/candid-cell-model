"""Exchange between exposed kinase and endosomal FIG4 phosphatase.

Q92562 RHEA:32955. PMID 33098764, structural and biochemical study,
supports a 5 VAC14:1 PIKfyve:1 FIG4 complex with FIG4 lipid activity
and steric restriction of kinase access to membrane substrates.
Count each exchangeable scaffold as one preassembled VAC14 pentamer.
Compare SPG11 recruitment at matched PI3P pulse. Include assembled in
both enzyme totals and five times assembled in VAC14 subunit balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_mtmr6 import kinase, bis, patch, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Fab1Switch(Component):
    source = (
        "PMID 33098764. Assume concerted assembly of competent forms "
        "with a unit encounter scale and 2 T residence, omitting "
        "phosphoregulation. Borrow MTMR6's primary turnover scale, "
        "removing only the 5-phosphate into cytosol. Water buffered."
    )
    kinase: Stock = reads_amount(U)
    fig4: Stock = reads_amount(U)
    pentamer: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * kinase * fig4 * pentamer,
                 per_cycle=[spend(1, kinase), spend(1, fig4), spend(1, pentamer), form(1, assembled)])
    detach = cycle(rate=release * assembled,
                   per_cycle=[spend(1, assembled), form(1, kinase), form(1, fig4), form(1, pentamer)])
    remove = cycle(rate=hydrolysis * assembled * substrate,
                   per_cycle=[spend(1, substrate), form(1, product), form(1, phosphate)],
                   publish_extent=True)


fig4 = cell.stock(cytosol, "endosomal_competent_fig4", U)
pentamer = cell.stock(cytosol, "endosomal_vac14_pentamer", U)
assembled = cell.stock(cytosol, "endosomal_pikfyve_vac14_fig4", U)
switch = Fab1Switch(kinase=kinase, fig4=fig4, pentamer=pentamer, assembled=assembled,
                    substrate=bis, product=patch, phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    switch, Access(pool=kinase).named("pikfyve_access"),
    Access(pool=fig4).named("fig4_access"),
    synthesis(fig4, 0.05 * U / T, source="Match PIKfyve supply."),
    degradation(fig4, 0.05 / T, source="Borrow free PIKfyve lifetime of 20 T."),
)
# Fixed scaffold pulse equivalent to 5 U subunits.
start: dict[Stock, Quantity] = {fig4: 1 * U, pentamer: 1 * U, assembled: 0 * U}
