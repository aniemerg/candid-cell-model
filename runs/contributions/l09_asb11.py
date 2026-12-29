"""Q8WXH4. PMID 24337577 supports ER-associated ASB11
binding and ubiquitylation of ribophorin 1. Assume access to
unassembled RPN1 on the cytosolic face and temporarily exclude
tagged material from TMEM258 pairing. Stop at the tagged membrane
pool. No chain topology, extraction or proteasome fate inferred.
Compare OST-A assembly and other CUL5 clients at fixed RPN1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_rpn1 import rpn1
from runs.contributions.l09_socs2 import ElonginExchange, pair, core, Recognition, donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Rpn1Tagging(Recognition):
    source = (
        "Borrow SOCS2 Elongin BC and activated CUL5-RBX2 assembly. "
        "Assume one RPN1 per assembled adaptor, 1 T unit capture "
        "and transfer, 2 T residence. Return the intact ligase after "
        "one donor package. Held counts in both OST and CRL inventories."
    )


adaptor, module, ligase, held, tagged = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_asb11", "asb11_elobc", "crl5_asb11", "crl5_asb11_rpn1", "er_tagged_rpn1",
))
parts: tuple[Component, ...] = (
    ElonginExchange(pair=pair, partner=adaptor, complexed=module).named("asb11_bc"),
    ElonginExchange(pair=module, partner=core, complexed=ligase).named("asb11_cul5"),
    Rpn1Tagging(free=ligase, client=rpn1, complexed=held, donor=donor, tagged=tagged),
    *(Access(pool=s).named("asb11_" + label + "_access") for s, label in (
        (adaptor, "free"), (module, "bc"), (ligase, "ligase"), (held, "held"),
    )),
    synthesis(adaptor, 0 * U / T, source="Optional ER-localized ASB11 supply."),
    degradation(adaptor, 0.1 / T, source="Borrow SOCS7 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
