"""Compare prebinding at low pit supply. Set l09_vldlr.parts[0].on
to zero and route.binding to 1/(U T) to replace concerted capture.
Follow LDLR access to PCSK9 and VLDLR entry after adaptor recovery.
Count one receptor and ligand before docking, adding one full
AP2/EPN3/DAB2 coat unit only after recruitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vldlr import surface, ligand, ready, selected
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VldlrCapture(Component):
    source = (
        "R-HSA-8855131 PMID 18039658 PCSK9-dependent VLDLR loss. "
        "Select a surface-binding-first mechanism, no ubiquitin step. "
        "Use one available DAB2 pit independent of AP2 alpha paralog, "
        "retaining l09_vldlr dynamin transit and complete abort. "
        "Match unit encounter and 2 T escape at each free-binding "
        "opportunity. Prebinding off in the concerted baseline. "
        "PMID 35579278 rows 2772/4933 total hepatic AP2A2/B1 "
        "194000/469000 copies per cell cannot specify free pit U."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    binding = parameter(0 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    selection = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * receptor * ligand,
                 per_cycle=[move(1, receptor, bound), spend(1, ligand)])
    leave = cycle(rate=escape * bound, per_cycle=[move(1, bound, receptor), form(1, ligand)])
    capture = cycle(rate=selection * bound * pit,
                    per_cycle=[move(1, bound, selected), spend(1, pit)], publish_extent=True)


bound = cell.stock(cytosol, "surface_uncoated_vldlr_pcsk9", U)
route = VldlrCapture(receptor=surface, ligand=ligand, bound=bound, pit=ready, selected=selected)
parts: tuple[Component, ...] = (route, Access(pool=bound).named("vldlr_prebound_access"))
start: dict[Stock, Quantity] = {bound: 0 * U}
