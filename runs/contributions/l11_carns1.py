"""Supply histidine to divert GAD1 and UPB1 products before matrix entry.

Compare ABAT delivery and beta-alanine import with CARNS1 supply and
initial enzyme omitted. Each dipeptide holds one histidine and one donor.
The sum of dipeptides tracks ATP consumed and Pi released by this route.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_taut import inside
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_upb1 import beta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HistidineLigation(Component):
    source = (
        "R03 A5YM72 5159-60, 5173. PMID 20097752, muscle enzyme and "
        "recombinant human and mouse CARNS1. GABA efficiency lower by "
        "14-26 fold. Assume 20-fold bias at equal donor units, low ATP "
        "and histidine, and a shared donor occupancy denominator with "
        "equal illustrative 1 U half levels. Assume unit-input turnover "
        "approaches 1/T with abundant beta-alanine. Buffer protons and "
        "cap competing access at twice that scale."
    )
    enzyme: Stock = reads_amount(U)
    his: Stock = reads_amount(U)
    gaba: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    homo: Stock = reads_amount(U)
    carnosine: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    bias = parameter(0.05, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    histidine_access = share(his, capacity=ceiling * his, grant=proportional)
    gaba_access = share(gaba, capacity=ceiling * gaba, grant=proportional)
    beta_access = share(beta, capacity=ceiling * beta, grant=proportional)
    _common = turnover * enzyme * his * atp / (gaba + beta + 1 * U)
    ligate_gaba = cycle(rate=_common * bias * gaba,
                        per_cycle=[move(1, gaba, homo), spend(1, his),
                                   move(1, atp, adp), form(1, pi)], publish_extent=True)
    ligate_beta = cycle(rate=_common * beta,
                        per_cycle=[move(1, beta, carnosine), spend(1, his),
                                   move(1, atp, adp), form(1, pi)], publish_extent=True)


enzyme = cell.stock(cytosol, "active_carns1", U)
his = cell.stock(cytosol, "histidine", U)
homo = cell.stock(cytosol, "homocarnosine", U)
carnosine = cell.stock(cytosol, "carnosine", U)
route = HistidineLigation(enzyme=enzyme, his=his, gaba=inside, beta=beta, atp=atp_c,
                          adp=adp_c, pi=phosphate_c, homo=homo, carnosine=carnosine)
# CARNS1 forms a 4-chain enzyme. Mature CARNS1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
carns1_assembly = homomer(
    "CARNS1", cytosol, enzyme, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB A5YM72 (CARNS1), RHEA:19297, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(carns1_assembly.chain, 0.1 * U / T, source="Assume replacement at unit CARNS1.")
loss = degradation(enzyme, 0.1 / T, source="Assume mean 10 T active lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, his: 0 * U, homo: 0 * U, carnosine: 0 * U}
parts = (*parts, *carns1_assembly.parts)
start.update(carns1_assembly.start)
