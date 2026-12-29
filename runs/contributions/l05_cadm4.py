"""Contact-associated CADM4 can route surface VEGFR2 to dephosphorylation.

Q8NFZ8 row 556693 (IPI with P35968) and PMID 25893857, confluent
human endothelial cells. Represent the PTPN13-dependent effect by a
reversible encounter with phosphorylated receptor followed by effective
dephosphorylation. Selective capture, direct catalysis and exclusion from
pits during the encounter are assumptions. No downstream signaling.

PMC4974401 reports constitutive endocytosis in primary endothelial cells.
Allow both free states to enter. Use the shared pit-associated adaptor
as a proxy for accessibility of clathrin-coated pits, without requiring
a specific DAB2 interaction. Follow one pass, retaining phosphorylation
identity after entry. The cytosolic inventory indexes membrane faces.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dab2 import pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ContactReceptor(Component):
    source = (
        "Q8NFZ8 GO:0043184. Count one tracked phosphosite per preassembled "
        "kinase-competent receptor unit. Assume fixed activation conditions, "
        "one ATP per autophosphorylation and buffered water. Synthetic "
        "1/T conversion at unit participants, slower constitutive entry."
    )
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    cadm: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    pits: Stock = reads_amount(U)
    entered: Stock = reads_amount(U)
    entered_marked: Stock = reads_amount(U)
    kinase = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    uptake = parameter(0.5 / (U * T), nonnegative=True)
    modify = cycle(
        rate=kinase * free * atp,
        per_cycle=[spend(1, free), spend(1, atp), form(1, marked), form(1, adp)],
        publish_extent=True,
    )
    capture = cycle(
        rate=binding * cadm * marked,
        per_cycle=[spend(1, cadm), spend(1, marked), form(1, bound)],
    )
    release = cycle(
        rate=dissociation * bound,
        per_cycle=[spend(1, bound), form(1, cadm), form(1, marked)],
    )
    reset = cycle(
        rate=removal * enzyme * bound,
        per_cycle=[spend(1, bound), form(1, free), form(1, cadm), form(1, pi)],
        publish_extent=True,
    )
    basal = flow(source=free, target=entered, rate=uptake * pits * free)
    phosphorylated = flow(source=marked, target=entered_marked, rate=uptake * pits * marked)


surface = cell.stock(cytosol, "surface_vegfr2", U)
marked = cell.stock(cytosol, "surface_phospho_vegfr2", U)
cadm4 = cell.stock(cytosol, "contact_cadm4", U)
bound = cell.stock(cytosol, "cadm4_phospho_vegfr2", U)
ptpn13 = cell.stock(cytosol, "active_ptpn13", U)
inside = cell.stock(cytosol, "internalized_vegfr2", U)
inside_marked = cell.stock(cytosol, "internalized_phospho_vegfr2", U)
contact = ContactReceptor(
    free=surface, marked=marked, cadm=cadm4, bound=bound, enzyme=ptpn13, atp=atp_c,
    adp=adp_c, pi=phosphate_c, pits=pit, entered=inside, entered_marked=inside_marked,
)
supply = synthesis(ptpn13, 0.1 * U / T, source="Assume a steady 1 U active phosphatase pool.")
loss = degradation(ptpn13, 0.1 / T, source="Assume a 10 T mean active lifetime.")
parts: tuple[Component, ...] = (contact, supply, loss)
# Add receptor and CADM4 as closed cohorts with no replacement during entry.
start: dict[Stock, Quantity] = {
    surface: 0 * U, marked: 0 * U, cadm4: 0 * U, bound: 0 * U,
    ptpn13: 1 * U, inside: 0 * U, inside_marked: 0 * U,
}
