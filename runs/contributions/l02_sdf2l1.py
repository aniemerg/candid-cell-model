"""Q9HCN8 SDF2L1. What does pairing with ERdj3 change for a client?

PMID 28597544 (human cells): stress-induced SDF2L1 and constitutive
SDF2 form a stable complex with ERdj3, associate with non-native
proteins and inhibit aggregation, and a BiP-blind ERdj3 mutant keeps
misfolded cargo on the ERdj3:SDF2L1 complex. PMID 31624144: ERdj3 is
retained in the ER when associated with SDF2 or SDF2L1, an ERdj3
dimer takes two SDF2L1 where ERdj3 alone is a tetramer, and the
complex suppresses aggregation without needing transfer to BiP.

Partner: free ERdj3 of l02_dnajb11, one SDF2L1 per ERdj3 unit from
the 2:2 complex. The pair holds the same exposed ER client longer
than ERdj3 alone and still hands it to BiP with one ATP. Paired
ERdj3 is outside the stress exit of l02_dnajb11, so SDF2L1 lowers
both free and client-bound ERdj3 secretion. More SDF2L1 keeps
clients out of the UGGT2 pool until BiP is available.

SDF2L1 arrival is a conditional stress input at zero. Constitutive
SDF2 is not separated. ERdj3 totals now include the paired and
paired-with-client forms here. The client is counted once in the
paired hold and never toward BiP.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_dnajb11 import ERdj3Transfer, free as erdj3
from runs.contributions.l05_ficd import adp_er, atp_er, bip, bound, client
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Sdf2l1Pairing(BAF45Binding):
    source = (
        "PMID 28597544 stable complex. Assumed unit encounter and a "
        "20 T dwell, tenfold longer than the generic 2 T contact, to "
        "stand for 'stable'. No affinity was reported in these units."
    )


class PairedTransfer(ERdj3Transfer):
    source = (
        "Same capture and BiP handoff as ERdj3 alone in l02_dnajb11. "
        "Spontaneous escape is slowed fourfold to a 20 T mean, an "
        "assumed stand-in for cargo retention on the complex in PMIDs "
        "28597544 and 31624144. One ATP per handoff. The pair returns "
        "intact. Aggregation itself has no stock in this cell."
    )


sdf2l1, pair, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_available_sdf2l1", "er_dnajb11_sdf2l1", "er_dnajb11_sdf2l1_uggt2_client",
))
# Mathieson PMID 29449567 Data 2 row 4250, non-dividing primary human
# hepatocytes, total SDF2L1 167.151 and 160.846 h. Gene-level match.
# Apply the mean to free SDF2L1 only on the 10 min/T sensitivity
# mapping l02_dnajc3 borrows. A proxy, not a measured free lifetime.
loss = 0.693147 / (163.9985 * 6)
parts: tuple[Component, ...] = (
    Access(pool=sdf2l1).named("l02_sdf2l1_free_access"),
    Access(pool=pair).named("l02_dnajb11_sdf2l1_access"),
    Access(pool=held).named("l02_dnajb11_sdf2l1_client_access"),
    Sdf2l1Pairing(scaffold=erdj3, partner=sdf2l1, assembled=pair,
                  release=0.05 / T).named("l02_sdf2l1_dnajb11_pairing"),
    PairedTransfer(free=pair, open_client=client, held=held, acceptor=bip, accepted=bound,
                   atp=atp_er, adp=adp_er, release=0.05 / T).named("l02_sdf2l1_paired_transfer"),
    synthesis(sdf2l1, 0 * U / T, source="Conditional ER-stress induction of SDF2L1."),
    degradation(sdf2l1, loss / T, source="Hepatocyte proxy as above."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
