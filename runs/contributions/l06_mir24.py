"""R-HSA-3209114 and PMID 18365017, human diploid fibroblasts.

Select the p16INK4A transcript, distinct from the ARF product of
CDKN2A. Treat coding and untranslated region contributions as a
single effective site. Assume reversible suppression of new starts
and unchanged completion of engaged chains. Use a stable message
pulse without guide-mediated degradation. One bound state withholds
an AGO2 and a TNRC6C from other guides. Released message can initiate
again, while released guide complex can bind another message.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_mir132 as risc, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class P16Target(risc.Mecp2Target):
    source = (
        "Borrow miR-132 unit encounters, 1 T residence and unloaded "
        "guide loss at 0.25/T. Use a mature miR-24 input excluded "
        "from the generic guide pulse. Keep downstream CDKs unresolved."
    )


guide, loaded, message, bound, engaged, protein = (
    cell.stock(cytosol, key, U) for key in (
        "mir24", "ago2_mir24", "p16ink4a_message", "p16ink4a_mir24_ago2_tnrc6c",
        "p16ink4a_engaged", "new_p16ink4a",
    )
)
parts: tuple[Component, ...] = (
    P16Target(guide=guide, ago2=risc.ago.ago2, loaded=loaded, effector=risc.effector,
              message=message, bound=bound),
    Access(pool=loaded).named("mir24_access"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_p16ink4a"),
    degradation(protein, 0.05 / T, source="Illustrative 20 T residence for newly made protein."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (guide, loaded, message, bound, engaged, protein)}
