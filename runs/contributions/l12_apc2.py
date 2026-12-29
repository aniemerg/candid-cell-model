"""O95996. PMID 9823329 supports brain APCL binding beta-catenin.
PMID 23840886 finds weaker beta-catenin association than APC in human
cell lines. Use only the relative direction in a neural pulse. Keep
the existing cytosolic Axin, kinases and beta-TrCP recognition route.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l12_apc_axin as path
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApclScaffold(path.DestructionScaffold):
    source = (
        "Transfer APC stoichiometry and CK1/GSK3 steps to one APC2 site. "
        "Assume half the effective APC capture rate and unchanged 2 T "
        "residence. Treat Axin and beta-catenin capture as one event. "
        "Assume rapid handoff on completion, ignoring scaffold oligomers."
    )


apcl, captured, primed = (
    cell.stock(cytosol, name, U) for name in (
        "available_apcl_sites", "apcl_axin_ctnnb1", "apcl_axin_ctnnb1_ps45",
    )
)
parts: tuple[Component, ...] = (
    ApclScaffold(apc=apcl, axin=path.axin, beta=path.beta, captured=captured, primed=primed,
                 degron=path.degron, ck1=path.ck1, gsk=path.gsk3, atp=path.atp_c, adp=path.adp_c,
                 bind=0.5 / (U * U * T)),
    synthesis(apcl, 0 * U / T, source="Conditional accessible neural APC2 pulse."),
    degradation(apcl, 0.05 / T, source="Borrow free APC loss, protect scaffold in use."),
)
# Exchange equal APC and APC2 site inputs and follow nuclear CTNNB1.
# Both intermediates retain one Axin and one client. Primed holds one
# phosphate, then three more transfers complete the common degron.
start: dict[Stock, Quantity] = {apcl: 0 * U, captured: 0 * U, primed: 0 * U}
