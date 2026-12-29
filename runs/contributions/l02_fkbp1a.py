"""Optional proline-limited cohort upstream of existing CCT delivery.

P62942 GO:0003755 (IEA 339254-6), GO:0006458 (TAS 339295).
Human FKBP12 activity was low in refolding protein assays despite
peptide activity (PMID 21510665). Assume accessible clients whose
trans state permits subsequent delivery, without inferring an FKBP12
interaction with CCT or assigning this requirement to existing clients.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_competition import waiting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ProlineExchange(Component):
    source = (
        "Reversible exchange with illustrative 4:1 trans preference. "
        "Catalysis speeds both directions equally, preserving equilibrium "
        "before capture. At 1 U FKBP12 the added rate is only 0.05/T "
        "versus 1/T assumed commitment. No measured kinetics transferred."
    )
    enzyme: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    basal = parameter(0.1 / T, nonnegative=True)
    catalysis = parameter(0.05 / (U * T), nonnegative=True)
    commitment = parameter(1 / T, nonnegative=True)
    forward = flow(source=cis, target=trans, rate=(basal + catalysis * enzyme) * cis)
    reverse = flow(source=trans, target=cis, rate=(basal + catalysis * enzyme) * trans * 0.25)
    deliver = flow(source=trans, target=ready, rate=commitment * trans, publish_total=True)


enzyme = cell.stock(cytosol, "active_fkbp1a", U)
cis = cell.stock(cytosol, "cct_client_cis", U)
trans = cell.stock(cytosol, "cct_client_trans", U)
exchange = ProlineExchange(enzyme=enzyme, cis=cis, trans=trans, ready=waiting)
supply = synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U.")
loss = degradation(enzyme, 0.1 / T, source="Synthetic 10 T lifetime exceeds pulse duration.")
parts: tuple[Component, ...] = (exchange, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, cis: 0 * U, trans: 0 * U}
