"""Optional normal intestinal APOB cohort.

R-HSA-83677 and doi:10.1152/physrev.00019.2011. In human intestine
nuclear C-to-U conversion leads to apoB48 while unedited message
encodes apoB100. Restrict this cohort to enterocytes. Use the existing
A1CF and APOBEC1 RNA pools after TAP delivery. Treat both templates as stable
over the pulse. Count products separately and assume equal ribosome
loading but roughly twice the residence for the longer protein.

Pool ER translocation and early lipidation with apoB48 completion.
One additional lipid allotment per mature particle is required for
the existing SAR1B route. Allotments count particle equivalents,
without assigning a lipid composition. ApoB100 fate left unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l04_apobec1 import message as short
from runs.contributions.l04_a1cf import message as long
from runs.contributions.l09_turnover import Access
from runs.contributions import l11_sar1b as export, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ParticleSupply(Component):
    source = "Assume 1 T for final assembly at unit lipid availability with MTP permissive."
    lipid: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=loading * protein * lipid,
                     per_cycle=[move(1, protein, particle), spend(1, lipid)], publish_extent=True)


busy48, busy100, b48, b100, lipid = (
    cell.stock(cytosol, name, U) for name in (
        "apob48_ribosomes", "apob100_ribosomes",
        "nascent_apob48_particle", "new_apob100", "intestinal_lipid_allotments",
    )
)
parts: tuple[Component, ...] = (
    # Degradation of poorly lipidated apoB48 in l09_apob48_disposal draws on
    # the same nascent protein as the assembly below, so it needs one policy.
    Access(pool=b48).named("nascent_apob48_access"),
    tr.Translation(message=short, free=tr.free, engaged=busy48, product=b48).named("translate_apob48"),
    tr.Translation(message=long, free=tr.free, engaged=busy100, product=b100,
                   turnover=0.5 / T).named("translate_apob100"),
    ParticleSupply(lipid=lipid, protein=b48, particle=export.particle),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (busy48, busy100, b48, b100, lipid)
}
