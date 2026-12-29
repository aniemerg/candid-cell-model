"""R-HSA-9913337. Escort one associated alpha/beta DAG1 pair to Golgi.

Use an independent ER pulse after SEA cleavage and trisaccharide
completion. PMID 17905726 supports cleavage and PMID 23929950
supports POMK substrate selection. Compare against the lumped
delivery in l10_pomgnt2 by moving input from triple here, never
adding both for one receptor. Do not redirect other O-mannose sites.
One pair presents one reporter M3 site and uses one COPII slot.
No additional generic membrane arrival is produced.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_dystroglycan import acceptor
from runs.contributions.l10_adpgk import adp_er, atp_er
from runs.contributions.l10_pomgnt2 import CoreM3Step, pomk
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PairedCoreM3(CoreM3Step):
    source = (
        "Reuse POMK unit encounter with one luminal ATP per pair. "
        "Retain product in ER before ordinary coat dispatch. "
        "Assume competent partner association through uncoating."
    )


triple, licensed, loaded, outbound = states = tuple(
    cell.stock(cytosol, "dag1_pair_" + label, U)
    for label in ("er_triple", "er_phosphorylated", "loaded", "outbound")
)
parts: tuple[Component, ...] = (
    PairedCoreM3(active=pomk, site=triple, donor=atp_er, product=licensed, released=adp_er),
    Budding(cargo=licensed, capacity=free, loaded=loaded, outbound=outbound,
            arrived=acceptor).named("dag1_pair_export"),
)
# Compare shared coat availability and Golgi linker extent under
# matched ER ATP supply. Count loaded once in the coat balance and
# all four states once in both DAG1 subunit balances.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
