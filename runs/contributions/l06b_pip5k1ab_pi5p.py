"""The minor type I PIPK reaction that starts the other route to surface PIP2.

R-HSA-1675810, "PI is phosphorylated to PI5P by PIP5K1A/B at the plasma
membrane". The cell already phosphorylates surface lipid with a type I
PIPK: l11_ap2_pip5k docks the gamma isoform on AP2 and converts pm_pi4p to
surface_pi45p2, the pool some twenty modules read. What it does not have
is the alpha and beta isoforms, nor the reaction in the claim, which skips
PI4P and takes plain PI straight to PI5P. The substrate is already here:
l11_scp2 delivers ER PI to its pm_pi pool and then lets PI4KA take it to
PI4P, so pm_pi has had exactly one fate. This gives it a second one and
follows the product to where it rejoins the first.

The answer to the claim question in two parts. The enzyme and form: a type
I PIP kinase, alpha or beta rather than the AP2-docked gamma, acting on
the unphosphorylated inositol ring, which is why the product carries its
phosphate at the 5 position instead of the 4. What distinguishes the
changed form downstream: PI5P is the one substrate of the type II kinases,
and a PIP4K puts the missing 4-phosphate on it, so PI5P reaches
surface_pi45p2 by a route that never passes through PI4P. The two routes
end in the same pool and compete for the same surface PI and the same ATP.

Evidence
- Tolias, Rameh, Ishihara, Shibasaki, Chen, Prestwich, Cantley and
  Carpenter, J Biol Chem 273, 18040 (1998), the packet's event reference
  PMID 9660759: purified type I PIP kinases phosphorylate
  phosphatidylinositol to PI5P and PI3P to PI(3,5)P2. Measured in vitro
  with purified enzyme and defined lipid.
- Rameh, Tolias, Duckworth and Cantley, Nature 390, 192 (1997), "A new
  pathway for synthesis of phosphatidylinositol-4,5-bisphosphate": the
  type II kinase phosphorylates PI5P at the 4 position, which is the
  downstream step wired here and the reason the 5-phosphorylated form is
  distinguishable at all.
- l10_pip4k2a carries the type II alpha equation with its measured ATP Km
  of 5 µM (PMID 26774281) and an assumed 1 U half occupancy in lipid. Its
  class is reused unchanged for the surface cohort, so the two
  compartments share one equation and one set of citations.

Measured, borrowed, assumed
- Measured: that type I PIPKs can make PI5P from PI, and that type II
  PIPKs make PI(4,5)P2 from PI5P.
- Borrowed: l10_pip4k2a's EndosomalAlphaTransfer equation and both of its
  constants for the type II step; its 0.05 U soluble ATP term, from a 5 µM
  Km at the local 100 µM/U mapping, for the type I step as well; the 20 T
  active lifetime used for these kinases; the 1 U half occupancy in lipid.
- Assumed, and the honest weak point: the type I maximum here is 0.1/T per
  active unit, a tenth of the 1/T this cell gives its principal lipid
  kinases. The cited work measured this activity in vitro and reported it
  as minor beside the PI4P reaction; no cellular rate and no ratio was
  measured, and which route dominates cellular PI5P is still argued, with
  PIKfyve a strong candidate the cell already models at the endosome
  through l03_mtmr6. The tenfold reduction encodes "minor" and nothing
  more, and is the first value to replace. Treat a run that shows PI5P
  arriving this way as illustrative, not as a claim about which route the
  cell uses.
- Also assumed: that the alpha and beta isoforms share one cohort. They
  are distinct genes, PIP5K1A Q99755 and PIP5K1B O14986, with different
  localisation; the event names them together and nothing here separates
  them, so one pooled cohort is declared and labelled as both.

Material and what another component sees
Each conversion takes one surface PI and one ATP and returns one ADP, with
the phosphate going onto the lipid rather than into the free pool, as in
every other kinase step in this cell. Nothing is created: PI5P that is
made here is drawn out of the same pm_pi that l11_scp2's PI4KA step draws
on, under the shared ceiling that pool now carries, so the two kinases
compete and the PI4P branch slows when this one runs. The surface type II
dimers of l06b_pip4k2_dimers, assembled from the free alpha subunit this
module declares, then move PI5P into surface_pi45p2, which recruits AP2 in
l11_ap2_seed, feeds the PLC and channel modules that read it, and in
l11_ptprn2 is hydrolysed back to an unresolved surface monophosphate.
Both kinases are retained and only their free cohorts are retired.

The whole branch is conditional on surface PI, which starts at zero and
only appears when l11_scp2 is given a carrier pulse, so the default cell
is unchanged. Cytosol stands for the cytoplasmic face of the membrane, as
elsewhere in these modules.

Change made in another owner's file: l11_scp2 now shares pm_pi. Its PI4KA
step and this one both spend that pool, and a pool two components spend
needs one policy, declared with the stock in its owner's file.

Comparison, once execution returns: with a fixed SCP2 pulse, compare
surface PI, PI4P, PI5P and PI(4,5)P2 with the type I alpha/beta cohort
present and absent, then with the surface type II cohort absent, which
should strand PI5P. Count one ATP per step on each route and check that
surface PI falls by the sum of both.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_pip4k2a import EndosomalAlphaTransfer
from runs.contributions.l11_scp2 import surface as pm_pi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceFiveTransfer(Component):
    source = (
        "PMID 9660759, purified type I PIPK on defined lipid. Direction "
        "and the 5 position are measured; no cellular rate is. Borrow the "
        "0.05 U soluble ATP term and the 1 U half occupancy in lipid from "
        "l10_pip4k2a, and assume a 0.1/T maximum per active unit, a tenth "
        "of this cell's principal lipid kinases, to encode that the cited "
        "work found this activity minor beside the PI4P reaction. One ATP "
        "per lipid, the phosphate staying on the lipid. Mg and H+ buffered "
        "and acyl species lumped, as in the modules this borrows from."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    transfer = cycle(
        rate=turnover * enzyme * substrate / (1 * U + substrate) * atp / (0.05 * U + atp),
        per_cycle=[move(1, substrate, product), move(1, atp, adp)],
        publish_extent=True,
    )


class SurfaceFourTransfer(EndosomalAlphaTransfer):
    source = (
        "Rameh et al., Nature 390, 192 (1997) for the 4-phosphorylation of "
        "PI5P. Reuse l10_pip4k2a's equation and both constants unchanged "
        "for a surface cohort of the same alpha isoform. That module keeps "
        "its endosomal pool separate, as its note requires; this is a "
        "second compartmental cohort of one gene product, the pattern the "
        "PI4K2A and PI4K2B cohorts already follow in this cell."
    )


# One pooled type I alpha/beta cohort, the free type II alpha subunit, and
# the product that distinguishes this route. One declaration, one start and
# one policy each, all here.
#
# Revised when R-HSA-1675776 was taken up: that event's catalyst is a PIP4K2
# dimer, not a monomer, so the type II pool here is the free subunit and
# l06b_pip4k2_dimers assembles it, owns the dimers and carries the transfer.
# The SurfaceFourTransfer class stays here and is imported there, so the
# equation has one definition. Nothing of this module imports that one.
type_one = cell.stock(cytosol, "pm_active_pip5k1ab", U)
alpha = cell.stock(cytosol, "pm_free_pip4k2a", U)
five = cell.stock(cytosol, "pm_pi5p", U)
parts: tuple[Component, ...] = (
    SurfaceFiveTransfer(enzyme=type_one, substrate=pm_pi, product=five,
                        atp=atp_c, adp=adp_c).named("l06b_pip5k1ab_pi_to_pi5p"),
    Access(pool=five).named("l06b_pm_pi5p_access"),
    # The free alpha subunit is drawn on by both dimer assemblies in
    # l06b_pip4k2_dimers and by its own loss, so it needs a shared ceiling.
    Access(pool=alpha).named("l06b_pm_free_pip4k2a_access"),
    *(
        part for enzyme, label in ((type_one, "type I alpha/beta"), (alpha, "free surface type II alpha"))
        for part in (
            synthesis(enzyme, 0.05 * U / T, source=(
                f"Assume balanced surface delivery of the {label} cohort at "
                "1 U, the convention l11_scp2 uses for PI4KA."
            )),
            degradation(enzyme, 0.05 / T, source=(
                "Borrow the 20 T active lifetime l10_pip4k2a and l11_pip4k2b "
                "use for this kinase family."
            )),
        )
    ),
)
start: dict[Stock, Quantity] = {type_one: 1 * U, alpha: 1 * U, five: 0 * U}
