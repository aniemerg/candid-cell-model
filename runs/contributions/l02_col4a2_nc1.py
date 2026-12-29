"""P08572, PMID 15899827 endothelial interaction assays with
albumin-tagged canstatin. Transfer only receptor selection to
exposed extracellular alpha2(IV) NC1. As for arresten, do not
infer intact fragment yield from bulk IV degradation. Exclude
intact protomers and matrix-bound NC1 from this tracer pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_tenascin import engaged
from runs.contributions.l02_vtn_uptake import receptor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CanstatinContact(MatrixContact):
    source = (
        "Borrow arresten 1/(U T) capture and 2 T residence for both "
        "integrins. Select talin-associated alphaVbeta3 and mobile "
        "alphaVbeta5, with one matrix contact at a time."
    )


fragment, three, five = states = tuple(cell.stock(cytosol, name, U) for name in (
    "extracellular_col4a2_nc1", "canstatin_avb3_talin", "canstatin_avb5",
))
parts: tuple[Component, ...] = (
    Access(pool=fragment).named("col4a2_nc1_access"),
    CanstatinContact(receptor=engaged, matrix=fragment, bound=three).named("nc1_avb3"),
    CanstatinContact(receptor=receptor, matrix=fragment, bound=five).named("nc1_avb5"),
)
# Compare tenascin capture and vitronectin endocytosis at equal
# integrin supplies. Each complex retains one NC1 and one integrin.
# Only the beta3 complex also retains one talin.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
