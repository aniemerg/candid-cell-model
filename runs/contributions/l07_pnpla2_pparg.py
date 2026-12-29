"""PNPLA2 from a PPARG:RXRA element with ASCOM, raising the lipase supply.

R-HSA-9859082 puts PNPLA2 among the PPARG target genes stimulated by
the PPARG:RXRA:MLL4,(MLL3)-ASCOM complex, citing PMID 27110487 and
listing ASH2L, DPY30, KDM6A, MED1 and MED10 as regulators without
stoichiometry.

Measured, human adipocytes, direction only. Barquissau 2016 (PMID
27110487, Mol Metab), the event's reference, differentiated human
multipotent adipose-derived stem cells to white adipocytes, treated
them with a PPARgamma or PPARalpha agonist between day 14 and day 18
and profiled the result by microarray and RT-qPCR with confirmation in
primary human preadipocytes, finding transcriptional changes that
raise both fatty acid anabolic and catabolic pathways. That is
agonist-driven direction in human adipocytes for the set this gene
belongs to.

What is missing, said plainly. No mapped PPAR response element for
PNPLA2 was located for this change, unlike the ADIPOQ, ANGPTL4, LPL,
FABP4, PLIN2 and PDK4 elements, where a promoter element was
identified in a primary paper. So this element is asserted in the
shape Reactome gives, resting on expression profiling alone. It is
weaker than its neighbours in this family, and a located element or a
chromatin immunoprecipitation would be the first improvement. It is a
hypothesis in the right direction, not a measured site.

Borrowed. PMID 24368734 places MLL4 with partial MLL3 redundancy at
PPARgamma-bound enhancers, as in l07_kmt2d and l07_kmt2c.

Reuse rather than rebuild. Call the PPARgamma target factory of
l04_acsl1_pparg with the PNPLA2 label, so the element, the
PPARgamma2:RXRalpha occupancy of l04_pparg_rxra, the one held KMT2D or
KMT2C WRAD complex standing for the ASCOM core, the single productive
state, the message and its decay keep the ACSL1 form and rates: 0.001
U element weight, 1/(U T) entry and 0.5/T escape for the pair, 1/(U T)
capture and 0.5/T release for one assembled complex, and the MNT
completion weight per element holding ASCOM.

Why the message raises a supply instead of translating. l05_pnpla2
supplies the droplet-active lipase through an effective 0.1 U/T flux
balanced against a 10 T loss at 1 U enzyme, which already pools
transcription, translation and droplet targeting, and l05_plin2_chka
and l10_pnpla2_2mag_to_dag both build on that standing enzyme. A
translated product may not also have an effective supply, and
replacing that flux would take the lipase to zero in the generic
baseline and change both of those. So the effective supply keeps its
one owner and this element raises it, as the inducible SIRT1 message
does in l07_sirt1_expression and the ELOVL5 and PDK4 supplies do in
l07_elovl5_pparg and l07_pdk4_pparg: at most twofold, half-maximal at
0.001 U message. The ceiling and midpoint are borrowed from that
pattern and are not measured for PNPLA2, and the increment absorbs
translation and droplet targeting together. The ACSL1 ligase supply in
the same file is a separate Synthesis and is untouched.

What another component sees. The element draws the one
PPARgamma2:RXRalpha pair, competing with the ADIPOQ, AGPAT2, ANGPTL4,
CEBPA, ELOVL5, FABP4, LPIN1, LPL, PDK4, PLIN1, PLIN2 and ACSL1
elements and the ELOVL3 cohort of l10_pparg, and holds one assembled
KMT2D or KMT2C complex away from enhancer H3K4 methylation. Then more
droplet lipase hydrolyses more sn-2 palmitoyl triacylglycerol to
1,3-diacylglycerol and free palmitate, which ACSL1 activates to
palmitoyl-CoA in the same file, and the monoacylglycerol route of
l10_pnpla2_2mag_to_dag sees the same enzyme group.

Which makes this element the counterweight to two others. PPARgamma2
raises the PLIN1 coat in l07_plin1_pparg and the PLIN2 coat through
l07_plin2_pparg, and a coated droplet is protected from lipolysis
until CHKA phosphorylation releases the coat in l05_plin2_chka; the
same receptor state now also raises the lipase that works on the
exposed lipid. So storage and mobilisation are driven together, as
the source paper's simultaneous rise in anabolic and catabolic
pathways describes, and the net direction is a result of the rates
rather than something asserted here.

Conditional on an adipocyte context: PPARgamma2 supply, free KMT2D and
free KMT2C are optional pulses in their owners, so the element is
empty and the lipase supply sits at its balanced value in the generic
baseline. Compare a PPARgamma2 pulse at low and high assembled KMT2D,
and follow the message, the lipase supply, droplet
triacylglycerol, 1,3-diacylglycerol, palmitate and palmitoyl-CoA, and
the pair and WRAD complexes the other elements lose. Implemented and
parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock
from runs import protein_turnover as pt
from runs.contributions import l04_acsl1_pparg as ascom, l05_pnpla2 as droplet
from runs.contributions.l07_sirt1_expression import SirtSupply


class Pnpla2Supply(SirtSupply):
    source = (
        "PMID 27110487 for direction only. Borrow the twofold limit and "
        "0.001 U message midpoint of the inducible SIRT1 supply. The "
        "increment absorbs translation and droplet targeting, and the "
        "basal value absorbs expression outside this element."
    )


# Element, pair occupancy, held ASCOM core, both outputs, the message,
# its decay and the one policy on the occupied element come from the
# ACSL1 factory with the PNPLA2 label.
promoter, amounts, message = ascom.ascom_message("pnpla2")
# The effective lipase supply keeps its one owner in l05_pnpla2; this
# element only scales it, and only the lipase, not the ACSL1 ligase
# supplied in the same file. The message is drawn by its decay alone.
supply, = (p for p in droplet.parts if isinstance(p, pt.Synthesis) and p.protein is droplet.lipase)
parts: tuple[Component, ...] = (
    *promoter,
    Pnpla2Supply(supply=supply.produce, message=message).named("l07_pnpla2_pparg_supply"),
)
start: dict[Stock, Quantity] = dict(amounts)
