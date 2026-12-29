"""Supply diferric transferrin with or without TFR2 at fixed TFRC sites.

Holo + both surface complexes + both recycling pools + returned apo
conserves transferrin. Each internalization feeds one two-Fe load into
l01_iron through l09_ferritin.iron. Receptors count binding sites and
are retained across each cycle. Use surface labels within cytosol.

R-HSA-5691150 is the binding step above, two holoTF on a TFR2 dimer
with lower affinity than TFRC (PMID 10409623 Kawabata et al. 1999,
PMID 12531241 Trinder and Baker 2003); dimers are counted here as
binding sites, one ligand each, which gives the same 2:1 ratio in site
terms. The free partner that the step consumes is the unoccupied TFR2
site, and until now that cohort was closed: TFR2 had no supply and no
loss at all, so nothing could change the receptor amount and the
with-or-without comparison had to be set by hand in the start state.

TFR2 supply and loss are added here, with the declaration they belong
to. Two things are distinguished. Measured: non-dividing primary human
hepatocyte TFR2 half-lives of 134.915 and 126.477 h (PMID 29449567,
Data 2 row 7497, gene-level total protein). On the 10 min/T convention
that l03_cpt2_reverse states locally that is about 8.8e-4/T, a cohort
effectively closed over any illustrative interval here. That figure
describes the hepatocyte steady state, in which most TFR2 is holoTF
occupied, so it is kept as the long-run anchor for the occupied form
and the surface complex and recycling pools are not degraded over this
interval, which also leaves the transferrin balance above intact.
Borrowed: the unoccupied receptor is given 0.05/T, a 20 T surface life
taken from the receptor and carrier cohorts of l08_spns2 and l10_mct1.
That split stands for the stabilization of TFR2 by diferric
transferrin reported in HepG2 cells (Johnson and Enns 2004, Blood);
the direction is theirs, the fold difference is not fitted, and
protection is represented by occupancy rather than by a measured
change in the degradation constant.

So holoTF now sets how much TFR2 the cell holds: binding moves sites
into the protected states and withdraws them from the pool that is
lost, while an empty bath leaves every site unoccupied and decaying.
Supply balances one unoccupied U at that loss. The TFR2 arm of the
comparison is now made by its supply rather than by its start amount,
as the KDM6A comparison separates stopping supply from switching off
catalysis: set the supply rate to zero for the arm without TFR2. The
downstream reaction that sees the change is this file's own TFR2 route
to l09_ferritin.iron, and through the shared extracellular holoTF pool
the TFRC route, which HFE competes with in l06_hfe.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_ferritin import iron
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TransferrinAccess(Component):
    source = "Assume proportional access to a finite extracellular pulse at twice unit TFRC demand."
    holo: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(holo, capacity=limit * holo, grant=proportional)


holo = cell.stock(cytosol, "external_diferric_transferrin", U)
apo = cell.stock(cytosol, "returned_apotransferrin", U)


def route(name: str, relative: float, available: Stock, bound: Stock, returning: Stock) -> Component:
    class TransferrinCycle(Component):
        source = (
            "Q9UP52 row 762098 IDA. PMID 18083267, receptor-dependent "
            "uptake in CHO cells. doi:10.1111/j.1440-1746.2007.04950.x "
            "summarizes ~25-fold lower binding affinity for TFR2. Borrow "
            "ratio as slower capture with equal off rates. Synthetic TFRC "
            "capture at 1/T per unit ligand and dissociation 0.5/T. Lump "
            "endocytosis, acid release and reduction into one 1 T step, "
            "followed by 1 T recycling. No apo rebinding or pH prediction."
        )
        sites: Stock = reads_amount(U)
        ligand: Stock = reads_amount(U)
        complex_pool: Stock = reads_amount(U)
        internal: Stock = reads_amount(U)
        empty: Stock = reads_amount(U)
        cargo: Stock = reads_amount(U)
        capacity = parameter(2 / T, nonnegative=True)
        choice_limit = share(complex_pool, capacity=capacity * complex_pool, grant=proportional)
        binding = parameter(relative / (U * T), nonnegative=True)
        escape = parameter(0.5 / T, nonnegative=True)
        uptake = parameter(1 / T, nonnegative=True)
        recycling = parameter(1 / T, nonnegative=True)
        bind = cycle(rate=binding * ligand * sites,
                     per_cycle=[spend(1, ligand), spend(1, sites), form(1, complex_pool)])
        release = cycle(rate=escape * complex_pool,
                        per_cycle=[spend(1, complex_pool), form(1, sites), form(1, ligand)])
        unload = cycle(rate=uptake * complex_pool,
                       per_cycle=[spend(1, complex_pool), form(1, internal), form(1, cargo)],
                       publish_extent=True)
        recycle = cycle(rate=recycling * internal,
                        per_cycle=[spend(1, internal), form(1, sites), form(1, empty)])

    return TransferrinCycle(sites=available, ligand=holo, complex_pool=bound,
                            internal=returning, empty=apo, cargo=iron).named(name)


tfrc, bound1, returning1, tfr2, bound2, returning2 = (
    cell.stock(cytosol, receptor + "_" + stage, U)
    for receptor in ("tfrc", "tfr2") for stage in ("available", "diferric", "returning")
)
first = route("tfrc_uptake", 1, tfrc, bound1, returning1)
second = route("tfr2_uptake", 0.04, tfr2, bound2, returning2)
parts: tuple[Component, ...] = (
    TransferrinAccess(holo=holo), first, second,
    # Binding and loss now both draw the unoccupied TFR2 sites, so they
    # carry one policy here, as l06_hfe gives the TFRC sites one.
    Access(pool=tfr2).named("unoccupied_tfr2_site_access"),
    synthesis(tfr2, 0.05 * U / T, source="Balance one unoccupied TFR2 U at the loss below."),
    degradation(tfr2, 0.05 / T, source="Borrowed 20 T life of the unoccupied receptor, as above."),
)
start: dict[Stock, Quantity] = {
    holo: 0 * U, apo: 0 * U, tfrc: 1 * U, tfr2: 0 * U,
    bound1: 0 * U, bound2: 0 * U, returning1: 0 * U, returning2: 0 * U,
}
