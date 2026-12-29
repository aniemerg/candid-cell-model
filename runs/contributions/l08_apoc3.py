"""P02656. PMID 9254056 found competition by lipid-free human
apolipoproteins against HDL binding to murine SR-BI in cultured
cells. Transfer the sign to human SCARB1 under an extracellular
apoC-III pulse. Exclude VLDL-associated protein and lipid transfer
by the lipid-free species. No ongoing secretion during binding.

At matched HDL, surface cholesterol and oxidized LDL vary lipid-free
apoC-III. Compare HDL-mediated sterol exchange and oxidized LDL
internalization. Count each contact in receptor and apoC-III totals,
leaving HDL particle and cholesterol totals unchanged by capture.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_scarb1 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApoCompetition(TransContact):
    source = (
        "One lipid-free molecule excludes one functional site. "
        "Borrow HDL association 1/(U T) and assume a 2 T dwell "
        "for reversible occupation. No affinity ranking inferred."
    )


outside = cell.stock(cytosol, "external_lipid_free_apoc3", U)
held = cell.stock(cytosol, "surface_scarb1_apoc3", U)
# SR-BI site blocking here and the HDL reservoir in l08_hdl_apoc both draw lipid-free apoC-III.
parts: tuple[Component, ...] = (
    ApoCompetition(receptor=free, sites=outside, occupied=held),
    Access(pool=outside).named("external_apoc3_access"),
)
start: dict[Stock, Quantity] = {outside: 0 * U, held: 0 * U}
