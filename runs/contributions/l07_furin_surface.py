"""R-HSA-9736953. Furin partitions out of the Golgi to the surface.

Measured. Mayer 2004 (PMID 15100235, J Histochem Cytochem;
high-resolution immunogold electron microscopy, Western blotting,
cell transfection and in vivo gene delivery of the furin cDNA, in
polarized intestinal and renal epithelial cells and in endothelial
cells of continuous, fenestrated and discontinuous capillaries)
assigns furin to endosomes and plasma membranes as well as to the
Golgi apparatus, and notes that the exact subcellular sites where its
substrates are processed remain elusive. The paper supports roles for
surface furin in endothelial permeability, basement membrane turnover
and shedding of transmembrane proteins.

Not measured here: any transport rate, any steady-state ratio between
the compartments, and what fraction of surface furin is active.

What is new, and what the source loses. This cell keeps one active
furin pool, in the Golgi, declared in l06_cdh1_cleavage, where it and
PCSK7 together remove the pro-cadherin prodomain before the beta- and
gamma-catenin-loaded forms go on to the TGN; l07_smad2_furin drives
that pool's supply from the SMAD2:SMAD4 element at the furin P1
promoter. Nothing took furin anywhere else, so the Golgi was the only
place it could act. This change gives it a second compartment. Furin
leaves the Golgi pool for the plasma membrane and comes back, so the
two see opposing changes and the partition settles at the ratio of
the two rates. Because the pro-cadherin cleavage reads the Golgi pool
and not the total, exporting furin slows prodomain removal there and
leaves more of that work to PCSK7, which is the concrete thing the
source losing furin does in this cell. The SMAD-driven supply now
fills two compartments rather than one.

What uses the delivered cargo, honestly. Nothing yet. The surface
roles Mayer 2004 supports, basement membrane turnover and ectodomain
shedding of transmembrane proteins, have no substrate at the surface
in this cell, so the delivered pool accumulates and returns rather
than catalysing anything. That is stated here instead of being hidden
in an effective rate, and a surface substrate is what would make the
destination side do work. The carrier itself is the furin molecule,
recycled by the return flow, so no separate coat or adaptor is
charged.

Borrowed. The 1/T mean transit and 0.5/T mean return of the
l07_gata2 import step and the l10_ccnd3 nuclear dwell, the same pair
of rates this cell uses wherever a compartment exchange is lumped.
With those values two thirds of the pool sits in the Golgi at steady
state, which is a guess at the partition, not a measurement.

Assumed. All surface furin is counted as active, as the Golgi pool
is. Transport machinery, coats and adaptors are implicit, as is the
endosomal pool the paper also reports, which is the third site and is
omitted here rather than merged into either of the two: it is unknown,
not zero, and adding it would split the return route. Apical and
basolateral surfaces are not distinguished, although the paper worked
in polarized cells. No separate surface loss is added, so a furin at
the surface is retired only after it returns, through whatever loss
its owner applies to the Golgi pool.

Conditional on nothing new: the Golgi pool starts where
l06_cdh1_cleavage puts it, so this route moves whatever furin that
module and l07_smad2_furin provide. Compare Golgi and surface furin,
mature pro-cadherin and the PCSK7 share of that cleavage across the
transit rate, and again with the SMAD2 element occupied and empty.
Count each furin once across the two compartments. Implemented and
parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_cdh1_cleavage import furin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FurinPartition(Component):
    source = (
        "R-HSA-9736953, PMID 15100235: immunogold electron microscopy assigns "
        "furin to plasma membranes as well as the Golgi in polarized "
        "epithelial and endothelial cells. Lump the transport machinery into "
        "a 1 T mean transit out and a 2 T mean dwell at the surface, the "
        "compartment-exchange pair this cell uses elsewhere; the paper gives "
        "a localisation, not a rate or a ratio. Furin is conserved across the "
        "two compartments and carries no separate surface loss."
    )
    golgi: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    recycling = parameter(0.5 / T, nonnegative=True)
    deliver = flow(source=golgi, target=surface, rate=transit * golgi, publish_total=True)
    retrieve = flow(source=surface, target=golgi, rate=recycling * surface, publish_total=True)


surface = cell.stock(cytosol, "surface_active_furin", U)
# The Golgi pool is declared and started in l06_cdh1_cleavage, where the
# prodomain removal reads it without spending it and its own loss does spend
# it, and its supply is driven from l07_smad2_furin. That pool now has two
# claimants, that loss and the export below, so its one allocation policy was
# added to its owner with this change. The surface pool declared here is
# spent only by the return flow and needs none.
parts: tuple[Component, ...] = (
    FurinPartition(golgi=furin, surface=surface).named("l07b_furin_surface_partition"),
)
start: dict[Stock, Quantity] = {surface: 0 * U}
