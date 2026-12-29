"""Q8N7A1. PMID 32200094 supports KLHDC1-mediated clearance
of prematurely terminated SELENOS. Assume an ER-inserted subset with
cytosol-accessible terminus and VCP-compatible tag. Exclude full
length protein and alternate CUL2 recognition. Compare RNF103 motor
occupancy at fixed VCP and ASB11 access at fixed activated core.
One client per held, tagged and engaged unit. Engaged also reserves
one motor. Count subsequent clients jointly with the ERAD cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_erad import extracted
from runs.contributions.l09_membralin import ExtractionQueue
from runs.contributions.l09_vcp import motor
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l09_socs2 import ElonginExchange, pair, core, Recognition, donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SelenosTagging(Recognition):
    source = (
        "Borrow SOCS2 Elongin BC and activated CUL5-RBX2 assembly. "
        "Assume one truncated SELENOS per assembled adaptor, 1 T unit capture "
        "and transfer, 2 T residence. Return the intact ligase after "
        "one donor package. Held counts in both client and CRL inventories."
    )


adaptor, module, ligase, held, tagged, client, engaged = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_klhdc1", "klhdc1_elobc", "crl5_klhdc1", "crl5_klhdc1_client", "er_tagged_short_selenos",
    "er_truncated_selenos", "vcp_truncated_selenos",
))
parts: tuple[Component, ...] = (
    ElonginExchange(pair=pair, partner=adaptor, complexed=module).named("klhdc1_bc"),
    ElonginExchange(pair=module, partner=core, complexed=ligase).named("klhdc1_cul5"),
    SelenosTagging(free=ligase, client=client, complexed=held, donor=donor, tagged=tagged),
    ExtractionQueue(available=motor, tagged=tagged, engaged=engaged, extracted=extracted,
                    atp=atp_c, adp=adp_c).named("extract_truncated_selenos"),
    *(Access(pool=s).named("klhdc1_" + label + "_access") for s, label in (
        (adaptor, "free"), (module, "bc"), (ligase, "ligase"), (held, "held"),
    )),
    synthesis(adaptor, 0 * U / T, source="Optional ER-localized KLHDC1 supply."),
    degradation(adaptor, 0.1 / T, source="Borrow SOCS7 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
