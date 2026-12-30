"""PDK4 from a PPARG:RXRA element with ASCOM, raising the kinase supply.

R-HSA-9859119 puts PDK4 among the PPARG target genes stimulated by the
PPARG:RXRA:MLL4,(MLL3)-ASCOM complex, citing PMID 27110487 and listing
ASH2L, DPY30, KDM6A, MED1 and MED10 as regulators without
stoichiometry.

Measured, human adipocytes. Barquissau 2016 (PMID 27110487, Mol
Metab), the event's reference, differentiated human multipotent
adipose-derived stem cells to white adipocytes, treated them with a
PPARgamma or a PPARalpha agonist between day 14 and day 18, profiled
the result by microarray and RT-qPCR with confirmation in primary
human preadipocytes, and made PDK4 central: it knocked PDK4 down with
siRNA while characterising the metabolic reprogramming that follows
PPAR activation. That is agonist-driven direction in human adipocytes.
No element, occupancy or fold change for the PPARgamma arm is taken
from it.

Measured, human gene, different receptor. Degenhardt 2007 (PMID
17669420, J Mol Biol) found human PDK2, PDK3 and PDK4 mRNA under
direct primary control of PPAR ligands in HEK293 cells, identified two
candidate PPAR response elements in the PDK4 gene and none in PDK1,
and demonstrated ligand responsiveness for seven sites across the
family, with PPARbeta/delta as the receptor it names as key. So a PPRE
on this gene is supported, but by PPARbeta/delta in kidney cells; the
PPARgamma assignment rests on Reactome and the human adipocyte agonist
profile above. The element here stands for the PPARgamma arm only, and
the PDK1 module l03_pdk1 should not inherit it: that gene had no
candidate site in the same analysis.

Borrowed. PMID 24368734 places MLL4 with partial MLL3 redundancy at
PPARgamma-bound enhancers, as in l07_kmt2d and l07_kmt2c.

Reuse rather than rebuild. Call the PPARgamma target factory of
l04_acsl1_pparg with the PDK4 label, so the element, the
PPARgamma2:RXRalpha occupancy of l04_pparg_rxra, the one held KMT2D or
KMT2C WRAD complex standing for the ASCOM core, the single productive
state, the message and its decay keep the ACSL1 form and rates: 0.001
U element weight, 1/(U T) entry and 0.5/T escape for the pair, 1/(U T)
capture and 0.5/T release for one assembled complex, and the MNT
completion weight per element holding ASCOM.

Why the message raises a supply instead of translating. l03_pdk4
supplies matrix PDK4 through MuscleKinaseSupply, an effective flux of
0.05 U/T halved at 1 U effective nuclear PERM1, which already pools
transcription, translation and mitochondrial import for a muscle pulse
and holds a 1 U standing kinase that l03_pdk1 and l03_pdk4_second both
build on. A translated product may not also have an effective supply,
and replacing that flux would take the kinase to zero in the generic
baseline and change the PDK1 and second-mark comparisons as well. So
the effective supply keeps its one owner and this element raises it,
as the inducible SIRT1 message does in l07_sirt1_expression and the
ELOVL5 supply in l07_elovl5_pparg: at most twofold, half-maximal at
0.001 U message. The twofold ceiling and the midpoint are borrowed
from that pattern and are not measured for PDK4. The two regulators
then compose: PERM1 repression and PPARgamma induction multiply, which
is an assumption of independence, not a measured interaction.

What another component sees. The element draws the one
PPARgamma2:RXRalpha pair, competing with the ADIPOQ, AGPAT2, ANGPTL4,
CEBPA, ELOVL5, FABP4, LPIN1, LPL and ACSL1 elements and the ELOVL3
cohort of l10_pparg, and holds one assembled KMT2D or KMT2C complex
away from enhancer H3K4 methylation. Then more matrix PDK4
phosphorylates more PDC E1 at one matrix ATP each, withdrawing it from
active capacity, so less pyruvate is decarboxylated, less acetyl-CoA
reaches citrate synthase, less citrate is made, and the NADH and CO2
that the oxidation steps release fall with it. PDP1 and PDP2 recovery
and the second mark in l03_pdk4_second see the larger phosphorylated
pool, and PDK1 in l03_pdk1 competes with a larger PDK4 cohort for the
same PDC. So a PPARgamma2 pulse now reaches the entry of carbon into
the citric acid cycle, which is the switch from glucose to fatty acid
oxidation the source paper describes.

Conditional on an adipocyte context: PPARgamma2 supply, free KMT2D and
free KMT2C are optional pulses in their owners, so the element is empty
and the kinase supply sits at its PERM1-set value in the generic
baseline. Compare a PPARgamma2 pulse at low and high assembled KMT2D,
and follow the message, the kinase supply, active and phosphorylated
PDC, acetyl-CoA and citrate, matrix ATP, and the pair and WRAD
complexes the other elements lose. Implemented and parsed only, not
run.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, reads_amount, reads_flow
from runs.contributions import l03_pdk4 as kinase, l04_acsl1_pparg as ascom
from runs.contributions import l10_ppara as alpha


class Pdk4Supply(Component):
    source = (
        "PMIDs 27110487 and 17669420 for direction only. Borrow the "
        "twofold limit and 0.001 U message midpoint of the inducible "
        "SIRT1 supply. The increment absorbs transcription beyond this "
        "element, translation and mitochondrial import, and composes "
        "multiplicatively with the PERM1 repression already in the "
        "baseline, which assumes the two act independently."
    )


    # One replaceable twofold ceiling. Both dimensionless inputs recover
    # their individual induction curves when the other receptor is absent.
    supply: Flow = reads_flow(U / T)
    message: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    _drive = (receptor + marked) / (1 * U) + message / (0.001 * U)
    induce = control(target=supply, replace=supply.baseline * (1 + _drive / (1 + _drive)))


# Element, pair occupancy, held ASCOM core, both outputs, the message,
# its decay and the one policy on the occupied element come from the
# ACSL1 factory with the PDK4 label.
promoter, amounts, message = ascom.ascom_message("pdk4")
# The effective PDK4 supply keeps its one owner in l03_pdk4; this
# element only scales it. The message is drawn by its decay alone.
parts: tuple[Component, ...] = (
    *promoter,
    Pdk4Supply(supply=kinase.supply.produce, message=message, receptor=alpha.receptor,
               marked=alpha.marked).named("pdk4_ppar_supply"),
)
start: dict[Stock, Quantity] = dict(amounts)
