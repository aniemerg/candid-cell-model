"""PSAP(195-273). The saposin B that lysosomal glycolipid hydrolases need.

R-HSA-1605736 names its substrate PSAP(195-273):Gb3Cer:PE, the saposin B
complex, not bare Gb3Cer. l09_gla cleaves the bare lipid and assumes
rapid presentation to each hydrolase; this file supplies the activator
that assumption stood in for, and l09_gla now reads it.

Measured. PMID 8804427, FEBS Lett 393:74-6, 1996: in a detergent-free
liposomal system, of the sphingolipid activator proteins only saposin B
stimulated degradation of globotriaosylceramide by recombinant human
lysosomal alpha-galactosidase. Saposin B is a lipid-presenting activator
and is not consumed, which is why it enters the rate as an occupancy and
not as a substrate. The abundance is set by measured protein loss: PMID
29449567 Data 2 row 3679 gives non-dividing primary human hepatocyte
PSAP half-lives of 25.745 and 23.848 h in two replicates, mean 24.7965 h,
at the gene level, which at the 10 min per T mapping the rest of this
cell uses is a loss coefficient of 0.693147/(24.7965*6 T). Synthesis
balances that at a 1 U reference, so the pool holds its own level: the
cathepsin processing of prosaposin into the four saposins is not
resolved, and the single-chain precursor's other roles are outside it.

Assumed, and deliberately conservative. The 0.1 U half-occupancy is an
assumption: no presentation constant is reported, and it is chosen low
on purpose, so that at the 1 U reference the factor is about 0.91 and
the rates landed in l09_gla are essentially unchanged. The gate
therefore bites only when saposin B falls, which is the case the
evidence speaks to, rather than silently rescaling existing behavior.
Saposin B serves several hydrolases, and the same pool should gate the
ARSA, GALC and ASAH1 steps whose events also name PSAP; only the two
galactosidase arms are wired here, by one author in one change.

What another component sees. A fall in saposin B lowers both arms in
l09_gla together: less Gb3Cer cleaved means less lactosylceramide for
GLB1 and so less of the lumen-facing GlcCer that GBA1 and ATP10B handle,
and the Gal2Cer branch in l10_gla_gal2cer yields with it. Implemented
and parsed only, not exercised.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_zinc import lysosome
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis

# Measured mean hepatocyte PSAP half-life of 24.7965 h at 10 min per T.
loss = 0.693147 / (24.7965 * 6 * T)
saposin_b = cell.stock(lysosome, "saposin_b", U)
parts: tuple[Component, ...] = (
    synthesis(saposin_b, loss * (1 * U), source="Balance the measured loss at a 1 U reference."),
    degradation(saposin_b, loss, source="Measured hepatocyte PSAP half-life, PMID 29449567 row 3679."),
)
start: dict[Stock, Quantity] = {saposin_b: 1 * U}
