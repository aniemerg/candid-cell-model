"""SCD from a PPARG:RXRA element with ASCOM, into the diiron desaturase.

R-HSA-9851539 puts SCD among the PPARG target genes stimulated by the
PPARG:RXRA:MLL4,(MLL3)-ASCOM complex, citing PMID 18697866 and listing
ASH2L, DPY30, KDM6A, MED1 and MED10 as regulators without
stoichiometry.

Measured, human, with a magnitude. Yao-Borengasser 2008 (PMID
18697866, J Clin Endocrinol Metab) is about this gene: SCD1 expression
was measured in subcutaneous adipose and vastus lateralis of 86
nondiabetic subjects, and after 10 weeks of pioglitazone, but not
metformin, there was a twofold increase in SCD1 mRNA and protein in
adipose tissue, with pioglitazone also raising SCD1 in cultured
adipocytes. SCD1 expression correlated positively with PPARgamma and
with other PPARgamma-responsive genes. So unlike the other targets in
this family, this one comes with a measured fold change in human
tissue: twofold at the message and at the protein, after a PPARgamma
agonist. Nothing here is calibrated to it, because the element weight,
the completion weight and the translation rates are all borrowed, so
the twofold is the magnitude this element should be checked against
rather than a number it reproduces. No element position or occupancy is
given by that paper, and the element carries no ligand condition of its
own, for the reason set out in l07_fabp4_pparg.

Not implemented, and unknown rather than zero. The same paper found
that knocking SCD1 down lowered lipin-beta, AGPAT2 and the adiponectin
R2 receptor and raised MCP-1 in adipocytes. All three of the lowered
genes are now in this cell, in l07_lpin1_pparg, l07_agpat2_pparg and
l10_adipor2, so a measured route from this enzyme back to their
expression exists and is not built: the paper gives no mechanism for
it, and guessing one would manufacture a feedback loop. Flagged here
because it would change the behavior of three modules at once.

Borrowed. PMID 24368734 places MLL4 with partial MLL3 redundancy at
PPARgamma-bound enhancers, as in l07_kmt2d and l07_kmt2c.

Reuse rather than rebuild. Call the PPARgamma target factory of
l04_acsl1_pparg with the SCD label, so the element, the
PPARgamma2:RXRalpha occupancy of l04_pparg_rxra, the one held KMT2D or
KMT2C WRAD complex standing for the ASCOM core, the single productive
state, the message and its decay keep the ACSL1 form and rates: 0.001
U element weight, 1/(U T) entry and 0.5/T escape for the pair, 1/(U T)
capture and 0.5/T release for one assembled complex, and the MNT
completion weight per element holding ASCOM.

One owner for the holoenzyme's source. l11_scd1 held the ER diiron
enzyme behind a zero-rate effective supply labelled an optional ER
holoenzyme pulse, starting at zero, so that route could not run without
a hand-set number. That placeholder was removed there and this file
owns the source instead. The translation absorbs ER insertion and diiron
centre loading, so every completed chain counts as holoenzyme, which
overstates competent enzyme by whatever fraction fails to load iron;
that is the replaceable part. The 50 T loss, the ferrous b5 sharing
policy that DiironDesaturation brings with it and everything else in
l11_scd1 are unchanged.

What another component sees. The element draws the one
PPARgamma2:RXRalpha pair, competing with the ADIPOQ, AGPAT2, ANGPTL4,
CEBPA, ELOVL5, FABP4, LPIN1, LPL, PDK4, PLIN1, PLIN2, PNPLA2 and ACSL1
elements and the ELOVL3 cohort of l10_pparg, and holds one assembled
KMT2D or KMT2C complex away from enhancer H3K4 methylation; the message
draws the shared ribosome pool. Then the desaturase converts
stearoyl-CoA to oleoyl-CoA, spending one oxygen and two reduced ER
cytochrome b5 per chain under the 2/T sharing ceiling it shares with
lathosterol desaturation in l02_sc5d, and competing for stearoyl-CoA
with the ELOVL3 elongation of l10_pparg, which the same receptor also
drives. The oleoyl-CoA it makes is the donor for GPAT3 and AGPAT1
acylation of 1-oleoyl LPA, for the PPARgamma-driven AGPAT2 of
l07_agpat2_pparg, for LPEAT2 in l01_lpeat2 and for oleoyl-PC formation
in l06_scd5, so this element reaches glycerolipid and phospholipid
assembly through a chain the cell already carries.

One thing it does not do. Oleoyl-CoA is not free oleate, and the weak
PPARgamma agonist read in l07_pparg_corepressor and
l07_pparg_coactivator is the free acid of l01_lipe. So this element
does not close a ligand loop on itself, even though it makes the same
C18:1 chain; a thioesterase step would be needed and none is assigned
here.

Conditional on an adipocyte context: PPARgamma2 supply, free KMT2D and
free KMT2C are optional pulses in their owners, so no desaturase is
made in the generic baseline, exactly as before this change. Compare a
PPARgamma2 pulse at low and high assembled KMT2D, and follow the
message, the holoenzyme, stearoyl- and oleoyl-CoA, reduced and
oxidized b5 with the lathosterol route, and the pair and WRAD complexes
the other elements lose. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_acsl1_pparg as ascom, l11_scd1 as desaturase, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell

# Element, pair occupancy, held ASCOM core, both outputs, the message,
# its decay and the one policy on the occupied element come from the
# ACSL1 factory with the SCD label.
promoter, amounts, message = ascom.ascom_message("scd")
engaged = cell.stock(cytosol, "scd1_ribosomes", U)
# The message is drawn only by its decay. The holoenzyme keeps its
# declaration, start and 50 T loss in l11_scd1, where only its own loss
# draws it, and is produced here.
parts: tuple[Component, ...] = (
    *promoter,
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=desaturase.active).named("l07_translate_scd1"),
)
# No ribosomes engaged at the start.
start: dict[Stock, Quantity] = {**amounts, engaged: 0 * U}
