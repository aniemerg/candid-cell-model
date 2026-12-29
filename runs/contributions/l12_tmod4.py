"""TMOD4 takes both of tropomodulin's contacts from the other isoforms.

Q9NZQ9 (UniProtKB 2026_04) TMOD4, skeletal tropomodulin: cytoplasm,
cytoskeleton; function lead "blocks the elongation and depolymerization of
the actin filaments at the pointed end"; GO:0005523 enables tropomyosin
binding (TAS, PMID:10662549); GO:0005865 located_in striated muscle thin
filament (IDA, PMID:25250574). Those two assertions are what is used here:
the tropomyosin contact and the striated thin-filament location. Neither
GO reference is read beyond the assertion it carries, and the tropomyosin
one is a traceable author statement rather than a direct assay, which is
why no affinity or ratio is taken from it.

Already present, and what this adds. The cell has one pointed-end cap
implementation: l01_tmod2 defines PointedEndCap with a three-subunit
footprint on decorated ends and owns the shared `tmod2_end_capacity`,
l12_tmod1 reuses it for TMOD1 and declares that pool's one access policy,
and l01_tmod3 adds the third isoform. l12b_tmod1_tpm3 adds tropomodulin's
other contact, the tropomyosin N-terminus, for TMOD1 on the skeletal TPM3
cohort of l12_tnnt1. The fourth isoform is the one missing, and it is the
isoform the record places on the striated thin filament, so it is given
both contacts by reusing both existing classes rather than by writing a
second capping or occupancy mechanism.

What changes over time, and what another component sees. Free TMOD4,
TMOD4-capped triplets and TMOD4-held TPM3 dimers. TMOD4 spends the same
finite `tmod2_end_capacity` that TMOD1, TMOD2 and TMOD3 draw on, so every
end it caps is one the other isoforms cannot, and it spends the same free
TPM3 dimers that l12b_tmod1_tpm3 withholds and that l12_tnnt1 decorates
onto slow ACTA1 to make blocked segments. A dimer held by TMOD4 is one
fewer blocked segment, so one fewer permissive segment after the calcium
gate and one fewer exchangeable calcium out of the pool SERCA competes
for. A capped triplet is three ACTB subunits of the l01_tmod2 filament
cohort masked until release. Both are reached through pools the cell
already has, and both reverse on release with every partner returned
whole.

Context. Striated thin-filament location is the condition under which this
isoform matters, and in this cell that condition is the slow skeletal
cohort of l12_tnnt1 being supplied; with no filament cohort and no end
capacity there is nothing to cap, and with no free dimers nothing to hold.
The TPM3 contact is given to TMOD4 because TMOD4 and that cohort are both
skeletal, not because an isoform preference was measured for this pair;
the measured preference in l12b_tmod1_tpm3 belongs to TMOD1.

Units and provenance. Measured: nothing new. Borrowed: the 1/(U^2 T)
association and 0.25/T release of PointedEndCap, and the 1/(U T)
association and 0.25/T release of NTerminusOccupancy, unchanged, so the
four isoforms differ only in amount and a revision to either contact
reaches all of them. Assumed: the effective supply and loss of free TMOD4
below, since no transcript, copy number or half-life for TMOD4 is in this
cell or in the hepatocyte tables in shared-cell/evidence, and one TMOD4
per dimer, following the assumption l12b_tmod1_tpm3 records.

Illustrative comparison, not a prediction. With the l12_tnnt1 cohort and
the end capacity supplied, raise TMOD4 supply from zero and compare
tmod1_capped_triplets, tmod4_capped_triplets, held TPM3 dimers and the
blocked and permissive segments. Implemented and parse-checked only; not
imported, compiled or exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_tmod2 import PointedEndCap, filament, opportunities
from runs.contributions.l09_turnover import Access
from runs.contributions.l12b_tmod1_tpm3 import NTerminusOccupancy
from runs.contributions.l12_tnnt1 import tpm
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Tmod4Cap(PointedEndCap):
    source = (
        "Keep the TMOD2 and TMOD1 scale, 1/(U^2 T) association and a 4 T "
        "residence, so that adding the skeletal isoform tests competition "
        "for the finite end capacity and not an invented affinity "
        "difference. Q9NZQ9 states that TMOD4 blocks both elongation and "
        "depolymerization at the pointed end, which is what the inherited "
        "cycle does: the three terminal subunits stay masked and return as "
        "intact polymer, never as free monomer."
    )


class Tmod4Tropomyosin(NTerminusOccupancy):
    source = (
        "GO:0005523 (TAS, PMID:10662549) asserts tropomyosin binding for "
        "TMOD4 without a site, rate or ratio, so the contact is modeled "
        "with the same association and release l12b_tmod1_tpm3 uses for "
        "TMOD1, and the held dimer is the same dead end: withheld from "
        "head-to-tail joining and from decorating actin. Assumed one TMOD4 "
        "per dimer. The residue-level N-terminal map recorded there is not "
        "transferred as a measurement for this isoform."
    )


free = cell.stock(cytosol, "tmod4_free", U)
capped = cell.stock(cytosol, "tmod4_capped_triplets", U)
held = cell.stock(cytosol, "tmod4_skeletal_tpm3_dimer", U)
# Owned here: the free TMOD4 cohort, its one supply, its one loss and its
# one access policy, which it needs because capping, the tropomyosin
# contact and the loss all spend it. The shared end capacity keeps the
# policy l12_tmod1 declares over it, the TPM3 dimers keep the one their
# owner l12_tnnt1 holds, and the filament cohort keeps l01_tmod2's; none
# of them gets a second policy, supply or loss here. Supply starts at zero
# so the default run is unchanged and the comparison above is what raises
# it; the loss matches the five-cap-residence lifetime l12_tmod1 assumes
# for free TMOD1, so the isoforms are retired on the same terms.
parts: tuple[Component, ...] = (
    Tmod4Cap(exposed=filament, free=free, opportunities=opportunities,
             capped=capped).named("l12_tmod4_pointed_end_cap"),
    Tmod4Tropomyosin(cap=free, dimer=tpm, held=held).named("l12_tmod4_tpm3_n_terminus"),
    Access(pool=free).named("l12_tmod4_access"),
    synthesis(free, 0 * U / T, source="Optional skeletal TMOD4 supply, raised by the comparison."),
    degradation(free, 0.05 / T, source="Assumed free lifetime of five cap residences, as TMOD1."),
)
# Count one TMOD4 across free, capped triplets and held dimers; three ACTB
# per capped triplet; one TPM3 dimer across free, held here, held by TMOD1
# and the blocked and permissive segments of l12_tnnt1.
start: dict[Stock, Quantity] = {free: 0 * U, capped: 0 * U, held: 0 * U}
