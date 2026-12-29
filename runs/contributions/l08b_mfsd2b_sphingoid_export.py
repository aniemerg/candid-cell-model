"""R-HSA-9695890. MFSD2B joins SPNS2, and both carry dihydro-S1P out.

The record names two catalysts, SPNS2 and MFSD2B, for one step from the
cytosol to the extracellular region. l08_spns2 already builds the SPNS2
half as facilitated diffusion of d18:1 S1P down its gradient. Two
supported parts of the same record are still missing, and this file
adds them without touching that one.

First, MFSD2B. PMID 29563527 (Kobayashi et al. 2018, Sci Rep) showed
that MFSD2B exports sphingosine 1-phosphate in erythroid cells, and
PMID 37390971 (Ghaderi and Levkau 2023) reviews it as the erythrocyte
and platelet exporter, so plasma S1P does not come from SPNS2 alone.
The Reactome summary names MFSD2A at that point while its title,
reference and the cited work are all MFSD2B; the title and the
reference decide it here, and MFSD2A stays the LPC transporter of
l12_mfsd2a and l08b_mfsd2a_lpc_dha. With both exporters present,
removing either one no longer stops export, which is the point of
having two.

Second, the cargo. PMID 23180825 (Nagahashi et al. 2013, FASEB J) is
titled for a transporter of phosphorylated sphingoid bases, plural, and
measured blood and lymph levels of them, so the saturated base is a
substrate of SPNS2 and not only d18:1 S1P. The cytosolic
sphinganine 1-phosphate pool declared in l12_sgpl1 had no way out of
the cell at all until now: SGPL1 cleavage was its only fate.

Evidence by kind. Measured: PMID 29563527 for MFSD2B export in human
erythroid cells and PMID 23180825 for phosphorylated sphingoid bases in
blood and lymph; PMID 37224812, the structural and functional work
behind l08_spns2, for the facilitated mechanism with no ATP charge.
Borrowed: every rate here. Both exporters use the SphingolipidRelease
class of l08_spns2 unchanged, so they inherit its 1/T turnover at unit
surface protein, its 1 U occupancy midpoint and its stop at zero
gradient; the salvage of the exported saturated base uses the
OuterLeafletSalvage class of l06_plpp3 unchanged, with its 1 T mean
transit back in. Assumed: that MFSD2B moves the two bases on the same
scales as SPNS2, and that neither exporter distinguishes them. Each
cargo reads the same transporter stock independently, so with both
pools loaded the combined export capacity of one transporter is
overstated. Replace with one shared saturable site when that matters.
Unknown, not zero: no selectivity, Km or turnover number for human
MFSD2B is used here, and no ATP or ion coupling is assigned to it.

What changes and who sees it. Cytosolic S1P and cytosolic
sphinganine 1-phosphate fall while the two outside pools rise, and
export stops when a gradient closes. On the cytosolic side SGPL1 in
l12_sgpl1 loses substrate, so hexadecanal and the phosphoethanolamine
that becomes CDP-ethanolamine fall with it, and the S1P lyase and
phosphatase routes of l10_sgpl1 and l11_sgpp1 draw on the same S1P.
Outside, S1PR1 in l08_s1pr1 and S1PR3 in l10_s1pr3 bind the released
d18:1 S1P and exchange Gi nucleotide, so an erythroid or platelet
MFSD2B cohort reaches those receptors without any SPNS2.

What uses the delivered cargo and recycles it. PLPP3 sits with its
active site facing out in l06_plpp3 and already dephosphorylates
exported d18:1 S1P for re-entry as free sphingosine. Lipid phosphate
phosphatases are not specific for the 4,5 double bond, so the same
surface PLPP3 stock is given the exported saturated base here: it
releases outside sphinganine and one outside phosphate, and the base
re-enters to the cytosolic sphinganine pool of l06_sphk2, where SPHK2
rephosphorylates it at ATP cost and returns it to the same
sphinganine 1-phosphate pool. That closes an export and salvage cycle
for the saturated base matching the one already present for S1P, and it
costs one ATP per turn. Applying the measured O14495 activity to the
saturated base is an extrapolation from PMC9213771, which used S1P;
the two substrates do not compete for PLPP3 in this form either.

Both exporters are read and retained. l08_spns2 owns the SPNS2 stock,
its supply and its loss. The MFSD2B cohort is declared here with zero
conditional synthesis, the same convention l08_spns2 uses for its
endothelial pulse: with no MFSD2B supplied, nothing in this file moves
S1P and only the SPNS2 route carries the saturated base. That zero is a
scenario choice for a cell that is not erythroid or a platelet, not a
claim that the protein is absent.

Compare outside S1P, S1PR1 occupancy, cytosolic
sphinganine 1-phosphate and CDP-ethanolamine at matched SPHK2 as MFSD2B
varies, including zero, and again with SPNS2 removed. Count the
saturated sphingoid backbone across the cytosolic phosphate, the
outside phosphate, outside free base and the cytosolic free base, plus
hexadecanal from cleavage. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_plpp3 import (
    OuterLeafletSalvage, active as plpp3, outside_s1p, phosphate as outside_phosphate,
)
from runs.contributions.l06_sphk2 import sphinganine
from runs.contributions.l08_spns2 import SphingolipidRelease, active as spns2
from runs.contributions.l09_sphingosine import s1p
from runs.contributions.l12_sgpl1 import substrate as dhs1p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


# Declared here with their starting amounts. The outside base and its
# phosphate start empty, which is a cleared extracellular face in this
# scenario rather than an unknown.
mfsd2b = cell.stock(cytosol, "surface_mfsd2b", U)
outside_dhs1p = cell.stock(cytosol, "sphinganine_1_phosphate_outside", U)
outside_base = cell.stock(cytosol, "sphinganine_outside", U)
parts: tuple[Component, ...] = (
    SphingolipidRelease(surface=mfsd2b, inner=s1p,
                        outer=outside_s1p).named("l08b_mfsd2b_s1p_export"),
    SphingolipidRelease(surface=mfsd2b, inner=dhs1p,
                        outer=outside_dhs1p).named("l08b_mfsd2b_dhs1p_export"),
    SphingolipidRelease(surface=spns2, inner=dhs1p,
                        outer=outside_dhs1p).named("l08b_spns2_dhs1p_export"),
    OuterLeafletSalvage(enzyme=plpp3, substrate=outside_dhs1p, base=outside_base,
                        phosphate=outside_phosphate,
                        inside=sphinganine).named("l08b_plpp3_dhs1p_salvage"),
    synthesis(mfsd2b, 0 * U / T, source="Erythroid or platelet pulse only, as for SPNS2."),
    degradation(mfsd2b, 0.1 / T, source="Borrow the 10 T surface residence of l08_spns2."),
)
start: dict[Stock, Quantity] = {mfsd2b: 0 * U, outside_dhs1p: 0 * U, outside_base: 0 * U}
