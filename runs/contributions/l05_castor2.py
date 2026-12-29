"""A6NHX0 CASTOR2. Pairs with CASTOR1 and holds GATOR2 without its
own arginine response.

PMID 26972053 (Chantranupong et al., Cell 2016, human cells and
purified proteins): CASTOR1 forms homodimers and heterodimers with
CASTOR2, both bind GATOR2, CASTOR1 binds arginine and CASTOR2 does
not, and arginine disrupts the CASTOR1-GATOR2 complex. l08_castor1
left CASTOR2 out. Its abundance here is unknown, so supply is off by
default and the existing CASTOR1 comparison is unchanged until a
CASTOR2 cohort is supplied.

Recruited partners: CASTOR1 homodimers, drawn into heterodimers by
subunit exchange, and CASTOR-free GATOR2 cages. Second step: free
GATOR2 scales Rag reloading through the gate in l08_castor1, so
GATOR2 held by CASTOR2 dimers lowers Rag-GTP and mTORC1 recruitment,
and the homodimer part does not release with arginine. Compare
Rag-GTP after equal arginine pulses as CASTOR2 varies. CASTOR2 is
conserved as 2 x homodimers (free and bound) + heterodimers (free
and bound) + loss; one cage per bound dimer.

Assumed: the heterodimer keeps the CASTOR1 arginine response with
the same 0.3 U half point (30 uM at 100 uM/U), through its single
CASTOR1 subunit. Docking 2/(U T) and release 0.4/T are the CASTOR1
scales. Exchange at 1/(U T) both ways gives no pairing preference.
Negligible arginine depletion by sensor sites. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_arg1 import arginine
from runs.contributions.l08_castor1 import free as gator2, sensor as castor1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CastorPairing(Component):
    source = "PMID 26972053 heterodimerization. Assumed symmetric subunit exchange between dimers."
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    pair_up = cycle(rate=exchange * first * second,
                    per_cycle=[spend(1, first), spend(1, second), form(2, mixed)])
    separate = cycle(rate=exchange * mixed * mixed,
                     per_cycle=[spend(2, mixed), form(1, first), form(1, second)])


class InsensitiveCapture(Component):
    source = (
        "PMID 26972053. CASTOR2 homodimer binds GATOR2 and has no "
        "arginine site. Borrow CASTOR1 docking and release."
    )
    dimer: Stock = reads_amount(U)
    cage: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    docking = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.4 / T, nonnegative=True)
    capture = cycle(rate=docking * dimer * cage,
                    per_cycle=[spend(1, dimer), move(1, cage, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[form(1, dimer), move(1, bound, cage)])


class MixedCapture(Component):
    source = (
        "PMID 26972053. Heterodimer binds GATOR2. Assume arginine acts "
        "through the CASTOR1 subunit with the l08_castor1 half point."
    )
    arg: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    cage: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    kd = parameter(0.3 * U, within=(0.001, 1000))
    docking = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.4 / T, nonnegative=True)
    capture = cycle(rate=docking * dimer * cage * kd / (kd + arg),
                    per_cycle=[spend(1, dimer), move(1, cage, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[form(1, dimer), move(1, bound, cage)])


castor2, mixed, held, held_mixed = stocks = tuple(
    cell.stock(cytosol, name, U) for name in (
        "uncomplexed_castor2_dimers", "uncomplexed_castor1_castor2_dimers",
        "castor2_gator2", "castor1_castor2_gator2",
    )
)
parts: tuple[Component, ...] = (
    CastorPairing(first=castor1, second=castor2, mixed=mixed).named("l05_castor_pairing"),
    InsensitiveCapture(dimer=castor2, cage=gator2, bound=held).named("l05_castor2_gator2"),
    MixedCapture(arg=arginine, dimer=mixed, cage=gator2,
                 bound=held_mixed).named("l05_castor1_castor2_gator2"),
    # Pairing, docking and loss draw on CASTOR2; separation and docking on mixed.
    Access(pool=castor2).named("l05_castor2_dimer_access"),
    Access(pool=mixed).named("l05_mixed_castor_access"),
    synthesis(castor2, 0 * U / T, source=(
        "Assumed. No Translation exists and abundance is unknown, not "
        "zero. Off until a CASTOR2 cohort is supplied."
    )),
    degradation(castor2, 0.05 / T, source="Assume 20 T free dimer lifetime, protected while bound."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
