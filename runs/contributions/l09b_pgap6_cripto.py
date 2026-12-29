"""PGAP6 sheds GPI-anchored CRIPTO from the cell surface.

UniProtKB 2026_04 Function sections for PGAP6 Q9HCN3 (TMEM8A, cell
membrane) and CRIPTO P13385 (TDGF1, cell membrane), citing PMID
27881714: PGAP6 is a GPI-specific phospholipase A2 that acts on
GPI-anchored proteins at the cell surface, with CRIPTO among its
substrates, releasing it from the membrane.

Which activity is altered, and in what direction. Downward, on NODAL
capture. l02_nodal pairs one surface CRIPTO per ALK4 type I chain and
builds NODAL:CRIPTO:ALK4:ACVR2A from that pair, drawing CRIPTO from
the single free pool of l06_cripto under the share policy published
with that route. Shedding removes CRIPTO from exactly that pool, so
more PGAP6 means fewer co-receptor pairs, less NODAL captured and
less of the phosphorylated complex downstream. Nothing else is
asserted: this element adds no new receptor and changes no rate in
l02_nodal, it only competes for the substrate.

The intermediate, resolved. PGAP6 is a phospholipase, not a protease,
so the product is the protein still carrying a lyso-GPI anchor and
released into the medium, not a fragment of CRIPTO. It is counted in
its own soluble stock rather than discarded, because shed CRIPTO has
been reported to retain activity in some assays and this element does
not resolve that: the soluble pool is deliberately not wired to any
receptor, so it is an accounted unknown and not an assumed zero. The
fatty acid released from the inositol is likewise not credited to any
pool, because the cell has no plasma-membrane free fatty acid stock
to receive it; that is a leak of this element, replaceable when one
exists.

Enzyme abundance and what the rates absorb. The active surface PGAP6
cohort is this element's own stock, membrane species indexed from
cytosol as in l09_aph1a. No PGAP6 Translation exists in this cell, so
its supply is one effective rate standing in for transcription,
translation, folding and delivery together, left at zero so the route
is silent by default, with a first-order loss for every route not
modelled. The cleavage coefficient, 1 per U per T at unit enzyme and
substrate, is borrowed from the surface cleavage steps this cell
already uses (the S3 cut in l09_aph1a) and is assumed, not measured:
PMID 27881714 reports the activity, not a turnover number, so this
coefficient absorbs enzyme specific activity, the GPI anchor species
and the lipid environment together. The enzyme is retained across
cycles, as a catalyst.

Implemented and not executed. No run, import or test was performed
for this change.
"""

from cellmodel import (Component, Quantity, Stock, T, U, cycle, form,
                       parameter, reads_amount, spend)
from runs.contributions.l06_cripto import free as cripto
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AnchorCleavage(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    shed: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=cleavage * enzyme * anchored,
                per_cycle=[spend(1, anchored), form(1, shed)],
                publish_extent=True)


enzyme = cell.stock(cytosol, "surface_active_pgap6", U)
shed = cell.stock(cytosol, "shed_lyso_gpi_cripto", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T,
              source="Optional surface PGAP6 cohort, off by default. No PGAP6 Translation "
                     "exists in this cell, so this one rate stands in for transcription, "
                     "translation, folding and surface delivery together."),
    degradation(enzyme, 0.1 / T,
                source="Borrow the 10 T surface-protein lifetime this cell uses for idle "
                       "cohorts, covering every loss route not modelled here."),
    AnchorCleavage(enzyme=enzyme, anchored=cripto, shed=shed).named("l09b_pgap6_sheds_cripto"),
)
# Illustrative start: no enzyme and no shed CRIPTO, so surface CRIPTO and the
# NODAL route of l02_nodal are unchanged until PGAP6 is supplied. Surface
# CRIPTO keeps its declaration, start and share policy with l06_cripto and
# l02_nodal. Compare CRIPTO:ALK4 pairs, captured NODAL and the phosphorylated
# complex across a PGAP6 pulse.
start: dict[Stock, Quantity] = {enzyme: 0 * U, shed: 0 * U}
