"""Draw on GOT2 aspartate to charge mitochondrial tRNA-Asp.

Q6PI48 GO:0004815 IDA 491231–32. Human mitochondrial AspRS
characterization (PMID 15779907) supports an active dimer and
PMID 16597625 supports the cognate tRNA-Asp substrate. GO:0050560
rows 491258–59 do not establish the size or fate of a physiological
tRNA-Asn cross-charging flux here. Leave that route unresolved.
Use the shared RARS2 charging scale and one ATP to AMP and PPi.
An illustrative downstream elongation demand returns the carrier
and requires the same small subunit inventory. No sequence assignment.

Assume half a unit of active dimer and one unit of uncharged carrier.
Renew enzyme over 20 T like EARS2. Matrix aspartate competes with
the reverse GOT2 reaction. No second amino acid source is introduced.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l03_ears2 as glu, l03_got2 as got, l03_mrps10 as mito
from runs.contributions import l03_rars2 as arg, l04_alkbh1 as met
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class AspAccess(Component):
    source = "Assume twice the nominal GOT2 throughput per available aspartate."
    available: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=ceiling * available, grant=proportional)


class AspCharging(arg.ArgCharging):
    source = "Q6PI48. Reuse the aminoacylation law with aspartate in the amino acid port."


class AspAddition(glu.GluElongation):
    source = "Illustrative Asp requirement after the f5C-sensitive matrix demand."


active = cell.stock(matrix, "active_dars2_dimers", U)
free = cell.stock(matrix, "trna_asp", U)
charged = cell.stock(matrix, "asp_trna_asp", U)
extended = cell.stock(matrix, "asp_extended_peptide", U)
charging = AspCharging(
    active=active, arg=got.aspartate, uncharged=free, charged=charged,
    atp=atp_m, amp=arg.amp, ppi=arg.ppi,
)
addition = AspAddition(
    ribosomes=mito.small, donor=charged, free=free, acceptor=met.extended, product=extended,
)
# Measured: non-dividing primary human hepatocyte DARS2 half-lives 81.902
# and 89.894 h (Mathieson et al., PMID 29449567, row 1131, gene-level).
# Mean on a 10 min per T clock. Supply moved to the cytosolic precursor
# of l03_dars2_import, which imports chains and closes the dimer here.
loss = 0.693147 / (85.898 * 6 * T)
parts: tuple[Component, ...] = (
    AspAccess(available=got.aspartate), charging, addition,
    degradation(active, loss, source="Measured hepatocyte half-life, PMID 29449567 row 1131."),
)
start: dict[Stock, Quantity] = {active: 0.5 * U, free: 1 * U, charged: 0 * U, extended: 0 * U}
