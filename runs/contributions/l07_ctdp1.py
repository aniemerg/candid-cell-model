"""A RAP74-associated FCP1 cohort can oppose CDK13 Ser2 labeling.

Q9Y5B0 RHEA:20629, PMID 12732728 and PMC55871 support human RAP74
association. PMC316795 supports CTD phosphatase activity and Pol II
recycling. Borrow a Ser2 effect during elongation from yeast genetics
(PMC312848). This extra route is conditional. No change to the PNUTS
Ser5 termination route or polymerase completion rate is assumed.

Offer free GTF2F1 and compare 0 vs 0.5 U nuclear FCP1. Reversible
binding competes with l07_tfiif assembly. A label removed before exit
reduces U2AF stimulation and permits CDK13 relabeling. Include released
phosphate and the ordinary completion reset in the cumulative CDK13
label balance. Keep this phosphate separate from metabolic Pi because
the original kinase draws from a buffered phosphate source.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions import l04_scaf8 as scaf, l07_cdk13 as ctd
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_tfiif import gtf2f1
from runs.nuclear_inventory import cell, nucleus


class FcpContact(NucleosomeContact):
    source = "PMID 12732728. One RAP74 per FCP1 with hypothetical 2 T mean residence."


class SerTwoRemoval(Component):
    source = (
        "PMC312848. Assume that only the SCAF8-free fraction can be "
        "erased. At unit complex use the CDK13 labeling scale. Water "
        "and divalent ions buffered. Polymerase itself is retained."
    )
    enzyme: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    erase = flow(
        source=signal, target=product,
        rate=activity * enzyme * ctd.unlabelled.of(signal, protected), publish_total=True,
    )


free = cell.stock(nucleus, "free_ctdp1", U)
active = cell.stock(nucleus, "rap74_ctdp1", U)
pi = cell.stock(nucleus, "ctdp1_released_phosphate", U)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U, pi: 0 * U}
binding = FcpContact(reader=free, free=gtf2f1, bound=active)
reset = SerTwoRemoval(enzyme=active, signal=ctd.labelled, protected=scaf.bound, product=pi)
parts: tuple[Component, ...] = (
    binding, reset,
    RemodelerAccess(pool=ctd.labelled).named("ser2_label_access"),
    RemodelerAccess(pool=free).named("ctdp1_access"),
    pt.synthesis(free, 0 * U / T, source="Optional nuclear CTDP1 supply."),
    pt.degradation(free, 0.1 / T, source="Borrow CDK13 10 T effective lifetime when free."),
)


# CTDP1 (UniProt Q9Y5B0, RHEA:20629) supplies the nucleus pool read by FcpContact.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "CTDP1", free, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
