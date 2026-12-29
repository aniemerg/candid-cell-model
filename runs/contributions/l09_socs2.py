"""O14508. PMID 21980433 supports Tyr487-dependent GHR
regulation by SOCS2. PMID 31182716 resolves the SOCS2-Elongin B/C
recognition module with an alternative pY595 peptide. Use only
a supplied pY487-accessible receptor tail per unit here. Stop at
ubiquitin commitment without assigning intact membrane GHR to a
cytosolic proteasome. Compare RAB40B tagging and elongin ABC at
matched GHR and UBE2F with different SOCS2 pulses.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_elob import ElonginExchange, pair
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2f import active as core
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GrowthReceptorRecognition(Recognition):
    source = (
        "Assume one competent SOCS2 module per neddylated core and "
        "one charged donor package per receptor. Borrow FEM1A 1 T "
        "unit-input capture and transfer, 2 T escape. Count occupied "
        "in GHR, SOCS2, elongin B/C and CUL5 balances. Ligase can "
        "dissociate only after client release."
    )


adaptor, module, ligase, ghr, occupied, tagged = (
    cell.stock(cytosol, name, U) for name in (
        "available_socs2", "socs2_elob_eloc", "active_crl5_socs2",
        "surface_ghr_py487", "crl5_socs2_ghr", "tagged_ghr_py487",
    )
)
parts: tuple[Component, ...] = (
    ElonginExchange(pair=pair, partner=adaptor, complexed=module).named("socs2_elongins"),
    ElonginExchange(pair=module, partner=core, complexed=ligase).named("socs2_cul5"),
    GrowthReceptorRecognition(free=ligase, client=ghr, complexed=occupied, donor=donor,
                              tagged=tagged),
    *(Access(pool=s).named("socs2_" + label + "_access") for s, label in (
        (adaptor, "free"), (module, "bc"), (ligase, "assembled"), (occupied, "client"),
        (core, "core"),
    )),
    synthesis(adaptor, 0 * U / T, source="Optional SOCS2 cohort."),
    degradation(adaptor, 0.1 / T, source="Borrow idle CUL5 lifetime, protect bound forms."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, module, ligase, ghr, occupied, tagged)}
