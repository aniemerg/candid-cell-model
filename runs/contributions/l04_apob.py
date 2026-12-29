"""Optional normal intestinal APOB cohort.

R-HSA-83677 and doi:10.1152/physrev.00019.2011. In human intestine
nuclear C-to-U conversion leads to apoB48 while unedited message
encodes apoB100. Restrict this cohort to enterocytes. Represent a
competent APOBEC1 editosome including RNA-binding cofactors. One
ammonia per edited RNA, counted as rapidly equilibrated ammonium.
Water and proton exchange implicit. Treat both templates as stable
over the pulse. Count products separately and assume equal ribosome
loading but roughly twice the residence for the longer protein.

Pool ER translocation and early lipidation with apoB48 completion.
One additional lipid allotment per mature particle is required for
the existing SAR1B route. Allotments count particle equivalents,
without assigning a lipid composition. ApoB100 fate left unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l11_sar1b as export, translation as tr
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class IntestinalProcessing(Component):
    source = (
        "Assume 1 T per capture at unit partners, conversion, release "
        "and export. Allow 2/T access across capture and unedited export."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    edited: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    conversion = parameter(1 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)
    availability = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    bind = cycle(rate=capture * precursor * enzyme,
                 per_cycle=[move(1, precursor, bound), spend(1, enzyme)])
    process = cycle(rate=conversion * bound,
                    per_cycle=[move(1, bound, modified), form(1, nitrogen)], publish_extent=True)
    detach = cycle(rate=release * modified,
                   per_cycle=[move(1, modified, edited), form(1, enzyme)])
    deliver = flow(source=edited, target=short, rate=transit * edited)
    bypass = flow(source=precursor, target=long, rate=transit * precursor)


class ParticleSupply(Component):
    source = "Assume 1 T for final assembly at unit lipid availability with MTP permissive."
    lipid: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=loading * protein * lipid,
                     per_cycle=[move(1, protein, particle), spend(1, lipid)], publish_extent=True)


active, precursor, bound, modified, edited = (
    cell.stock(nucleus, name, U) for name in (
        "active_apobec1_editosome", "intestinal_apob_transcript", "editosome_apob",
        "editosome_edited_apob", "edited_apob",
    )
)
short, long, busy48, busy100, b48, b100, lipid = (
    cell.stock(cytosol, name, U) for name in (
        "apob48_mrna", "apob100_mrna", "apob48_ribosomes", "apob100_ribosomes",
        "nascent_apob48_particle", "new_apob100", "intestinal_lipid_allotments",
    )
)
parts: tuple[Component, ...] = (
    IntestinalProcessing(enzyme=active, precursor=precursor, bound=bound, modified=modified,
                         edited=edited, short=short, long=long, nitrogen=ammonium),
    tr.Translation(message=short, free=tr.free, engaged=busy48, product=b48).named("translate_apob48"),
    tr.Translation(message=long, free=tr.free, engaged=busy100, product=b100,
                   turnover=0.5 / T).named("translate_apob100"),
    ParticleSupply(lipid=lipid, protein=b48, particle=export.particle),
    synthesis(active, 0 * U / T, source="Optional enterocyte complex pulse only."),
    degradation(active, 0.1 / T, source="Assume 10 T lifetime of free nuclear complexes."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (active, precursor, bound, modified, edited, short, long, busy48, busy100, b48, b100, lipid)
}
