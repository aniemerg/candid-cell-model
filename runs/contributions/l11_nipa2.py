"""Follow SLC41A1 export after varying external magnesium.

Compare surface NIPA2 and Mg influx. Recruitment can rise while
substrate falls. Count both transporter locations, both Mg pools and
matrix transfers. Evaluate only during an imposed inward voltage drive.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l07_slc41a1 import mg_in, mg_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MagnesiumRecruitment(Component):
    source = (
        "Q8N8Q9 RHEA:29827. PMID 18667602 oocyte electrogenic uptake "
        "Km 0.31 mM and recruitment during low extracellular magnesium. "
        "Assume 1 mM/U bath and maximal turnover 0.05/T matching TRPM6 "
        "reference. Omit reversal and other substrates. Assume 1 U "
        "recruitment midpoint, 1 T fastest delivery and 2 T surface "
        "residence. Share endosomal pool with turnover above 2/T."
    )
    endosome: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    supply = parameter(1 / T, nonnegative=True)
    retrieval = parameter(0.5 / T, nonnegative=True)
    half = parameter(0.31 * U, within=(0.001, 1000))
    maximum = parameter(0.05 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(endosome, capacity=limit * endosome, grant=proportional)
    recruit = flow(source=endosome, target=surface, rate=supply * endosome / (1 + outside / (1 * U)))
    return_pool = flow(source=surface, target=endosome, rate=retrieval * surface)
    uptake = flow(source=outside, target=inside, rate=maximum * surface * outside / (half + outside),
                  publish_total=True)


endosome = cell.stock(cytosol, "early_endosome_nipa2", U)
surface = cell.stock(cytosol, "surface_nipa2", U)
parts: tuple[Component, ...] = (
    MagnesiumRecruitment(endosome=endosome, surface=surface, outside=mg_out, inside=mg_in),
    synthesis(endosome, 0.05 * U / T, source="Assume unit endosomal steady stock."),
    degradation(endosome, 0.05 / T, source="Borrow SLC41A1 20 T lifetime during endosomal residence."),
)
start: dict[Stock, Quantity] = {endosome: 1 * U, surface: 1 * U}
