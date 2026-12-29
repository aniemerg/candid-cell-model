"""Start with separate AP-5 chains instead of matched partner sets.

At limiting beta5 compare AP-5-dependent CIMPR return and IDS arrival.
Count beta5 in free, paired, available and coat-bound states. Keep
the preassembled coat and partner input empty to isolate assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_ap5m1 import Ap5Completion, mu, coat
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HalfAdaptor(Ap5Completion):
    source = (
        "Q2VPB7 PMID 22022230 AP-5 composition and BioGRID interaction "
        "3106854 AP5B1/AP5M1. Reserve beta5 with mu5 and zeta with "
        "sigma5 by analogy to other adaptors. Assume one copy each "
        "without inferring obligate isolated dimers. Use AP5M1 "
        "4/(U T) association for each pair at 0.25 U inputs."
    )


class CoatCompletion(Ap5Completion):
    source = (
        "CPX-5181. Join the two reservations into the same reusable "
        "tetramer as AP5M1 assembly. Borrow its 4/(U T) rate and "
        "assume negligible subunit loss on the retrieval timescale."
    )


beta, zeta, sigma, first, second = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_ap5b1", "free_ap5z1", "free_ap5s1", "ap5b1_ap5m1", "ap5z1_ap5s1"))
parts: tuple[Component, ...] = (
    Access(pool=mu).named("ap5m1_partner_access"),
    HalfAdaptor(mu=mu, partners=beta, ready=first).named("ap5_beta_mu"),
    HalfAdaptor(mu=sigma, partners=zeta, ready=second).named("ap5_zeta_sigma"),
    CoatCompletion(mu=first, partners=second, ready=coat),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
