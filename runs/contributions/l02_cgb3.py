"""R-HSA-378978 PMIDs 1688430 and 16123088. UniProt P0DN87
distinguishes CGB3 type 2 from CGB7 type 1. Compare their use of
finite CGA and COPII in a placental producer without LH or FSH beta.
For a separate LHCGR-positive recipient compare Gs exchange across
extracellular mixtures. One CGA and one CGB3 in every type 2 dimer
including receptor-bound. No tissue-to-tissue transport kinetics.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l02_cgb7 as cg
from runs.contributions.l09_cga import route
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeTwoDispatch(cg.ChorionicDispatch):
    source = "Assume complete glycosylation and match CGB7 constitutive 2 T delivery."


class TypeTwoCoupling(cg.LhcgrCoupling):
    source = (
        "Borrow type 1 association 1/(U T), release 0.5/T and Gs "
        "exchange 1/(U² T). No potency difference inferred."
    )


assembly, states = route("cgb3")
outside = cell.stock(cytosol, "extracellular_hcg_type2", U)
occupied = cell.stock(cytosol, "surface_lhcgr_hcg_type2", U)
parts: tuple[Component, ...] = (
    *assembly,
    TypeTwoDispatch(golgi=states[-1], outside=outside),
    Access(pool=cg.receptor).named("lhcgr_ligand_access"),
    TypeTwoCoupling(receptor=cg.receptor, ligand=outside, occupied=occupied, trimer=cg.gs.trimer,
                    active=cg.gs.active, partners=cg.partner, donor=cg.gtp, released=cg.gdp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, outside, occupied)}
