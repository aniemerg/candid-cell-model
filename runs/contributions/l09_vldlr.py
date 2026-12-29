"""R-HSA-8855130, PMID 18039658. Interpret event label VLDL
as VLDLR per receptor degradation evidence. No lipoprotein particle
assigned. Compare LDLR sorting and dynamin demand at matched PCSK9.
Count one receptor and ligand per selected, arrived or committed
unit. First two also hold the DAB2 pit footprint. Lysosomal membrane
uses the cytosolic surface index before lumenal digestion. Hepatocyte
AP2 totals and bulk half-lives cannot set local pit occupancy.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_pcsk9_coat import (
    PcskTransit, ligand, ready, loaded, idle, gdp, phosphate_c, competent, pit,
)
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VldlrTransit(PcskTransit):
    source = (
        "Use a DAB2-compatible AP2 site as a conditional proxy. "
        "Borrow LDLR 1/(U² T) capture, 0.5/T escape, 1/(U T) "
        "transit and 1/T coat return. Assume a single dynamin GTP "
        "budget per receptor. Lump endosome maturation into transit."
    )


surface, selected, arrived, committed = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_vldlr", "surface_coated_vldlr_pcsk9", "lysosome_coated_vldlr_pcsk9",
    "lysosomal_membrane_vldlr_pcsk9",
))
parts: tuple[Component, ...] = (
    VldlrTransit(cargo=ligand, receptor=surface, site=ready, selected=selected, internal=arrived,
                 dynamin=loaded, released=idle, gdp=gdp, pi=phosphate_c, coat=competent,
                 adaptor=pit, terminal=committed),
    Access(pool=surface).named("surface_vldlr_access"),
    Access(pool=selected).named("coated_vldlr_access"),
    synthesis(surface, 0 * U / T, source="Optional mature receptor pulse."),
    degradation(surface, 0.05 / T, source="Borrow PC5A extracellular lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
