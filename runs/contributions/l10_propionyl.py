"""Follow one propionyl pulse to the TCA entry pool, counting acyl carbon only.

R03 CPX-6169 GO:0005759 locates PCC in matrix. UniProt P05165 (human
catalytic activity) supplies the 1 ATP, 1 bicarbonate and 1 phosphate
stoichiometry. Reactome human MCEE R-HSA-71012 and MUT R-HSA-71010
motivate distinct D and L intermediates before succinyl-CoA entry.
Assume initially product-free forward passage with buffered protons,
biotin-loaded PCC and adenosylcobalamin-loaded mutase. Holoenzymes are
held stable over this 4 T pulse, excluding assembly and replacement.
All starts and rates illustrative. At unit enzyme, bicarbonate and acyl
amounts, 3 U ATP gives 0.6 U/T carboxylation, comparable to 0.5 U/T
downstream passage so intermediate residence is visible.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MatrixATPAccess(Component):
    source = "Assume up to one pool per T shared proportionally with nucleotide export."
    available: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    allocation = share(available, capacity=ceiling * available, grant=proportional)


class PropionylCarboxylation(Component):
    source = "CPX-6169 Description (ECO:0000353 physical evidence), P05165 as above."
    active: Stock = reads_amount(U)
    propionyl: Stock = reads_amount(U)
    bicarbonate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.2 / (U * U * U * T), nonnegative=True)
    capture = cycle(
        rate=activity * active * propionyl * bicarbonate * atp,
        per_cycle=[spend(1, propionyl), spend(1, bicarbonate), spend(1, atp),
                   form(1, product), form(1, adp), form(1, pi)],
        publish_extent=True,
    )


class AcylIsomerization(Component):
    source = "Human Reactome R-HSA-71012 and R-HSA-71010. Net forward approximation."
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    convert = flow(source=substrate, target=product, rate=activity * active * substrate,
                   publish_total=True)


propionyl = cell.stock(matrix, "propionyl_coa", U)
bicarbonate = cell.stock(matrix, "bicarbonate", U)
d_methylmalonyl = cell.stock(matrix, "d_methylmalonyl_coa", U)
l_methylmalonyl = cell.stock(matrix, "l_methylmalonyl_coa", U)
succinyl = cell.stock(matrix, "succinyl_coa", U)
pcc = cell.stock(matrix, "active_pcc", U)
mcee = cell.stock(matrix, "active_mcee", U)
mmut = cell.stock(matrix, "active_mmut", U)
access = MatrixATPAccess(available=atp_m)
carboxylase = PropionylCarboxylation(
    active=pcc, propionyl=propionyl, bicarbonate=bicarbonate, product=d_methylmalonyl,
    atp=atp_m, adp=adp_m, pi=phosphate,
)
epimerase = AcylIsomerization(
    active=mcee, substrate=d_methylmalonyl, product=l_methylmalonyl,
).named("mcee")
mutase = AcylIsomerization(
    active=mmut, substrate=l_methylmalonyl, product=succinyl,
).named("mmut")
parts: tuple[Component, ...] = (access, carboxylase, epimerase, mutase)
# No propionyl pulse in the reference condition. Initiate with changing().
start: dict[Stock, Quantity] = {
    propionyl: 0 * U, bicarbonate: 1 * U, d_methylmalonyl: 0 * U,
    l_methylmalonyl: 0 * U, succinyl: 0 * U, pcc: 1 * U, mcee: 1 * U, mmut: 1 * U,
}
