"""UPF-O14894-Q13541. mTORC1 held by arginine-loaded TM4SF5 keeps
phosphorylating cap-bound 4E-BP1.

PMID 30956113 (Jung et al. 2019, only the abstract and the UniProt
O14894 entry were read): TM4SF5 binds active mTOR when arginine is
sufficient, binds SLC38A9 throughout, and this arginine efflux
complex raises mTORC1 output. UniProt names S6K1 and 4E-BP1 as the
phosphorylated targets.

l09_tm4sf5 takes surface mTORC1 into the transport complex, where it
reached no substrate, so TM4SF5 lowered 4E-BP1 phosphorylation. Here
the held kinase carries on the Thr70 and Ser65 steps of l05_4ebp1,
the second of which frees MAP1B cap. The exported arginine still acts
on Rag loading through CASTOR1 in l08_castor1. At equal lumenal
arginine vary TM4SF5 and compare cap release. mTORC1 and TM4SF5 are
retained. TM4SF5 starts at zero, so the default cell is unchanged.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_4ebp1 import adp_c, atp_c, bound, cap, marked, released
from runs.contributions.l09_tm4sf5 import complexed


class HeldKinaseOutput(Component):
    source = (
        "No turnover is reported for mTORC1 inside the TM4SF5 complex. "
        "Assume the same 1/(U U T) per site as free surface mTORC1 in "
        "l05_4ebp1, with the order Thr70 then Ser65 kept from there."
    )
    kinase: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    thr70 = cycle(rate=activity * kinase * bound * atp,
                  per_cycle=[move(1, bound, marked), move(1, atp, adp)], publish_extent=True)
    ser65 = cycle(rate=activity * kinase * marked * atp,
                  per_cycle=[move(1, marked, released), move(1, atp, adp), form(1, cap)],
                  publish_extent=True)


parts: tuple[Component, ...] = (
    HeldKinaseOutput(kinase=complexed, bound=bound, marked=marked, released=released,
                     cap=cap, atp=atp_c, adp=adp_c).named("l09_tm4sf5_mtorc1_4ebp1"),
)
start: dict[Stock, Quantity] = {}
