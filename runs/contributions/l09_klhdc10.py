"""An alternative post-extraction route to the RQC proteasome reserve.

R-HSA-9954721 and PMID 33909987 identify alanine-tailed clients of
CRL2-KLHDC10. Supply only untagged extracted peptide with an exposed
tail. LTN1-committed clients already travel to l06_rqc.extracted.
Treat NEDD8-K699-CUL2:RBX1 and KLHDC10 as a matched precursor set
with rapid final assembly on the shared Elongin pair. No additional
NEDD8 use after delivery of the modified scaffold.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_elob import ElonginExchange, pair
from runs.contributions.l06_rqc import extracted
from runs.contributions.l08_pex5l_tag import PeroxisomalUbiquitination, e2
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TailCapture(Component):
    source = (
        "Assume one competent tail per substrate and irreversible docking "
        "over the tagging interval at the FEM1A unit encounter scale. "
        "After the third transfer return the active ligase in 1 T."
    )
    client: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    finished: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=binding * client * ligase,
                 per_cycle=[spend(1, client), spend(1, ligase), form(1, bound)])
    detach = cycle(rate=release * finished,
                   per_cycle=[spend(1, finished), form(1, ligase), form(1, product)],
                   publish_extent=True)


class TailTagging(PeroxisomalUbiquitination):
    source = (
        "Reactome specifies three Ub:UBE2D2. Assume the existing pooled "
        "cytosolic UBE2D stock can provide this activity. As for LTN1, "
        "use one precharged package per step with PEX5L transfer rates."
    )


precursor = cell.stock(cytosol, "neddylated_cul2_rbx1_klhdc10_sets", U)
active = cell.stock(cytosol, "active_crl2_klhdc10", U)
client = cell.stock(cytosol, "extracted_alanine_tailed_peptide", U)
stages = tuple(cell.stock(cytosol, f"klhdc10_tail_ub_{i}", U) for i in range(4))
bound = tuple(cell.stock(cytosol, f"klhdc10_tail_ub_{i}_with_ube2d_ub", U) for i in range(3))
assembly = ElonginExchange(pair=pair, partner=precursor, complexed=active).named("klhdc10_exchange")
capture = TailCapture(client=client, ligase=active, bound=stages[0], finished=stages[3], product=extracted)
steps = tuple(
    TailTagging(occupied=stages[i], e2=e2, package=donor, complexed=bound[i],
                tagged=stages[i + 1]).named(f"klhdc10_transfer_{i + 1}")
    for i in range(3)
)
parts: tuple[Component, ...] = (
    assembly, capture, *steps, Access(pool=active).named("klhdc10_access"),
    Access(pool=precursor).named("klhdc10_precursor_access"),
    synthesis(precursor, 0.025 * U / T, source="Assume delivery balancing 0.25 U free sets."),
    degradation(precursor, 0.1 / T, source="Borrow E2 free lifetime. Protect assembled sets."),
)
# Count active, stages and bound in B/C totals. Bound also sequesters
# E2 and one incoming ubiquitin. Vary client at fixed PEX5L input.
start: dict[Stock, Quantity] = {
    precursor: 0.25 * U, active: 0 * U, client: 0 * U,
    **{s: 0 * U for s in (*stages, *bound)},
}
