"""Optional mitochondrial R-NADHX tracer, distinct from cytosolic damage.

YJEFN3 activity and mitochondrial location are both hypotheses from
ancestral annotations. Track hydration damage as reduced nucleotide.
Only S-epimer dehydration restores free NADH, leaving oxidation to the
existing matrix system. Count R + S + cumulative repair for tracer balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l03_oxidation import nadh
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l12_naxd import HydrateRepair
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HydrateEpimerase(Component):
    source = (
        "A6XGL0 rows 868290 and 873745 IBA. PMC3308837 mammalian AIBP "
        "and CARKD repair system: extrapolate reversible epimerization "
        "to YJEFN3. No direct evidence of its matrix kinetics. Assume "
        "buffered ions, no ATP or redox cofactor spent on epimerization, "
        "equal forward and reverse hazards of 1/T at unit enzyme, and "
        "a 4/T ceiling for return plus repair at 3 U reference matrix ATP."
    )
    enzyme: Stock = reads_amount(U)
    r: Stock = reads_amount(U)
    s: Stock = reads_amount(U)
    forward = parameter(1 / (U * T), nonnegative=True)
    reverse = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(s, capacity=ceiling * s, grant=proportional)
    convert = flow(source=r, target=s, rate=forward * enzyme * r)
    revert = flow(source=s, target=r, rate=reverse * enzyme * s)


active = cell.stock(matrix, "candidate_yjefn3", U)
naxd = cell.stock(matrix, "active_naxd", U)
r = cell.stock(matrix, "r_nadhx", U)
s = cell.stock(matrix, "s_nadhx", U)
switch = HydrateEpimerase(enzyme=active, r=r, s=s)
repair = HydrateRepair(
    enzyme=naxd, damaged=s, repaired=nadh, atp=atp_m, adp=adp_m, phosphate=phosphate,
).named("matrix_naxd")
parts: tuple[Component, ...] = (
    switch, repair,
    *(part for enzyme in (active, naxd) for part in (
        synthesis(enzyme, 0 * U / T, source="Supply both active matrix cohorts explicitly."),
        degradation(enzyme, 0.05 / T, source="Borrow illustrative cytosolic NAXD 20 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {q: 0 * U for q in (active, naxd, r, s)}
