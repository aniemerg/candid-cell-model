"""Epithelial FGF3 pulse. Compare IIIb versus IIIc message at matched
total message and FGF3 input. IIIb now draws ribosomes and can recruit
PLCG1 away from other receptors. Count one FGF3 per loaded monomer
and two per dimer including primed and PLC-bound states. Follow early
activation only, without inferring a cardiac fate from PLCG1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l04_esrp1 import message_b
from runs.contributions.l06_fgfr2c import Fgfr2c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_flt1 import free, product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Fgfr2b(Fgfr2c):
    source = (
        "PMID 7592624 mouse Fgf3 competition ID50 ~0.8 nM for IIIb vs "
        "~9 nM for FGFR2 IIIc. Transfer preferred pairing only, omit "
        "weaker cross-binding. IC50 is not an on-rate. Assume permissive "
        "heparan sulfate and borrow FGFR2c intracellular chemistry and "
        "illustrative 1/(U T) capture and kinase, 0.5/(U T) pairing, 1/T release."
    )


# Surface bookkeeping on cytosolic coordinates as in l06_fgfr2c.
fgf3 = cell.stock(cytosol, "pericellular_fgf3", U)
engaged, receptor, loaded, dimer, marked, bound = stocks = tuple(
    cell.stock(cytosol, "fgfr2b_" + name, U)
    for name in ("ribosomes", "surface", "fgf3", "dimer", "marked", "plcg1")
)
parts: tuple[Component, ...] = (
    tr.Translation(message=message_b, free=tr.free, engaged=engaged, product=receptor).named("translate_fgfr2b"),
    degradation(receptor, 0.05 / T, source="Assume effective surface delivery and 20 T free lifetime as for IIIc."),
    Access(pool=receptor).named("fgfr2b_access"),
    Access(pool=loaded).named("fgfr2b_loaded_access"),
    Access(pool=bound).named("fgfr2b_bound_access"),
    Fgfr2b(receptor=receptor, ligand=fgf3, loaded=loaded, dimer=dimer, marked=marked,
           bound=bound, plc=free, activated=product, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (fgf3, *stocks)}
