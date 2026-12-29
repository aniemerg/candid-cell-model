"""Q7Z5L7. Can secreted podocan limit collagen available to DDR1?

PMID 15063725 supports an N-glycosylated protein binding type I
collagen. Select mature secretory cargo after ER folding and assume
bulk COPII transit with permissive glycan maturation. Use a single
accessible collagen contact, temporarily excluding DDR1 as a steric
hypothesis. No causal assignment of p21 or growth outcomes. The
hepatocyte total (PMID 35579278 EV2 Tab3) cannot set extracellular
concentration or the fraction competent for export.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PodocanContact(ProteoglycanRetention):
    source = "Borrow biglycan 1/(U T) capture and 4 T residence for the single-site comparison."


er, loaded, outbound, golgi, outside, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_glycosylated_podn", "copii_podn", "outbound_podn", "golgi_podn",
    "matrix_podn", "matrix_podn_collagen_i",
))
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("podn_exit"),
    SurfaceDelivery(arrived=golgi, exposed=outside).named("podn_secrete"),
    Access(pool=outside).named("podn_access"),
    PodocanContact(core=outside, partner=collagen, bound=held),
    synthesis(er, 0 * U / T, source="Conditional completed ER pulse."),
    degradation(outside, 0.05 / T, source="Borrow free cochlin 20 T residence."),
)
# At fixed collagen input compare DDR1-SHP2 recruitment across
# podocan supplies. Each state counts one podocan. Add loaded to
# coat capacity and held to intact type I collagen.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
