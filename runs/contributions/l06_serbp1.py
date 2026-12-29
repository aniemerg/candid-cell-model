"""Compare eEF2 available for translocation and free ribosomes for
initiation at matched SERBP1 and differing Rag activation. Count one
eEF2, SERBP1 and 80S per stored complex. No stalled message or damage.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_eef2 import active
from runs.contributions.l06_gator import active as mtor
from runs.contributions.translation import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SerbpStorage(Component):
    source = (
        "Q8NC51 PMID 36691768 mammalian SERBP1 dependence of dormant "
        "80S formation under mTORC1 inhibition. Do not assign direct "
        "human phosphorylation from yeast Stm1. Assume an eEF2-positive "
        "subset and inhibitory midpoint 0.5 U active mTORC1. Borrow "
        "HABP4 1/(U^2 T) capture and 4 T residence. Closed pulse, "
        "hepatocyte total half-lives 50.265 and 49.657 h PMID 29449567 "
        "are not calibrated to T."
    )
    protein: Stock = reads_amount(U)
    eef2: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    dormant: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    store = cycle(rate=association * protein * eef2 * ribosome * (0.5 * U) / (0.5 * U + signal),
                  per_cycle=[move(1, ribosome, dormant), spend(1, eef2), spend(1, protein)],
                  publish_extent=True)
    resume = cycle(rate=release * dormant,
                   per_cycle=[move(1, dormant, ribosome), form(1, eef2), form(1, protein)],
                   publish_extent=True)


protein = cell.stock(cytosol, "free_serbp1", U)
dormant = cell.stock(cytosol, "dormant_serbp1_eef2_80s", U)
parts: tuple[Component, ...] = (
    SerbpStorage(protein=protein, eef2=active, signal=mtor, ribosome=free, dormant=dormant),
)
start: dict[Stock, Quantity] = {protein: 0 * U, dormant: 0 * U}
