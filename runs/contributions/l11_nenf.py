"""Compare hemopexin capture and LRP1 delivery during local neudesin
secretion. Sum all cargo forms including one NENF and one ferric heme
in holo. End at heme-dependent ligand competence, before signaling.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l11_a1m import outside
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HemeLoading(SkaPairing):
    source = (
        "Q9UMX5 PMID 18056703 recombinant neudesin binds hemin, "
        "Neuro2a conditioned medium supports occupied ligand. Assume "
        "one extracellular ferric heme B per secreted apo molecule, "
        "1/(U T) encounter, 0.5/T escape. Restrict to a common local "
        "fluid with hemopexin. Route a folded ER cohort PMID 31536960 "
        "through generic COPII and post-Golgi secretion. No receptor "
        "assignment. PMID 29449567 Data 2 row 2991 hepatocyte half-lives "
        "68.457/88.668 h do not determine extracellular turnover."
    )


er, loaded, mobile, golgi, apo, holo = stocks = tuple(cell.stock(cytosol, stage + "_nenf", U)
    for stage in ("er", "copii", "outbound", "golgi", "outside_apo", "outside_holo"))
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=mobile, arrived=golgi).named("nenf_export"),
    SurfaceDelivery(arrived=golgi, exposed=apo).named("nenf_secretion"),
    HemeLoading(first=apo, second=outside, pair=holo),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
