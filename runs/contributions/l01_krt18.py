"""Epithelial K18-dependent recycling restores channels to LMTK2 and chloride flux.

Count each contact once toward both total CFTR and total K8:K18.
Keep the LMTK2 mark through transit. No implicit phosphatase.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dnajb6 import dimer
from runs.contributions.l11_lmtk2 import inside, marked_inside, surface, marked
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KeratinReturn(Component):
    source = (
        "PMID 23045527, WT CFTR in epithelial cells, K18 tail contact enhances "
        "apical recycling. Assume one available K18 per K8:K18 dimer and "
        "equal access for both internal phosphoforms. Model only the added "
        "route, with capture 1/(U T) and effective return 1/T including "
        "endosomal sorting and fusion. No conversion of hepatocyte hours to T."
    )
    site: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    deliver = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=bind * site * internal,
                    per_cycle=[move(1, internal, contact), spend(1, site)])
    recycle = cycle(rate=deliver * contact,
                    per_cycle=[move(1, contact, membrane), form(1, site)], publish_extent=True)


basal, phosphorylated = (cell.stock(cytosol, "k18_cftr_" + state, U)
                         for state in ("internal", "internal_lmtk2"))
parts: tuple[Component, ...] = (
    Access(pool=dimer).named("krt18_contacts"),
    KeratinReturn(site=dimer, internal=inside, contact=basal, membrane=surface).named("k18_return"),
    KeratinReturn(site=dimer, internal=marked_inside, contact=phosphorylated,
                  membrane=marked).named("k18_marked_return"),
)
start: dict[Stock, Quantity] = {basal: 0 * U, phosphorylated: 0 * U}
