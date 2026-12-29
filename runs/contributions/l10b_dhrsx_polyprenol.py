"""R-HSA-9937298. DHRSX oxidizes polyprenol to polyprenal, the step both
dolichol modules in this cell were waiting for.

The 2024 revision of dolichol biosynthesis (Cell 187:3585-3601.e22, PMID
38821050, a pseudoautosomal glycosylation disorder prompting the
revision) put DHRSX at both ends of the carrier's reduction: it oxidizes
polyprenol to polyprenal first, SRD5A3 then reduces the alpha-isoprene
double bond to dolichal, and DHRSX reduces that aldehyde to dolichol.

What was missing. l02_dolichol builds the cis-prenyl chain on DHDDS:NUS1
and dephosphorylates dehydrodolichyl diphosphate to er_polyprenol, with
its own comment that it stops before the DHRSX oxidation; nothing
consumed that alcohol. l10_srd5a3 runs the two reductions and DOLK
phosphorylation on a separately supplied polyprenal cohort, with its own
comment that it starts after the initial DHRSX oxidation. The de novo
route therefore ran into a dead end on one side and began from an
unsupplied pool on the other. This is the one step between them, and it
uses the DHRSX cohort l10_srd5a3 already supplies and retires, so no
second enzyme pool is created and no new stock is declared.

What limits the step, and what sees the change. The DHRSX cohort itself,
which now serves both ends of the same pathway: the oxidation here and
the dolichal reduction in l10_srd5a3 read one protein, so the first and
last steps of carrier reduction compete, and a limitation that would
once have blocked only the last step now also starves the first. The de
novo chain supply, through the cis-prenyltransferase and the
dephosphorylation of l02_dolichol, which this now draws on. And
cytosolic NAD+, shared with every dehydrogenase that spends the l06_ldh4
pair, so this oxidation adds a small NADH credit where the two
reductions after it spend NADPH, which is the cofactor asymmetry the
revised pathway introduces.

Where the product goes. The polyprenal joins the pool SRD5A3 reduces to
dolichal, which DHRSX reduces to dolichol, which DOLK phosphorylates with
CTP to the dolichyl phosphate that l02_dolichol hands to DPAGT1 to start
the N-glycan. So a de novo chain can now reach the glycosylation
machinery without being supplied as polyprenal by hand, and the two
modules describe one connected route.

Counts. One carrier chain per molecule, conserved from polyprenol
through polyprenal, with chain lengths pooled at release as l02_dolichol
does. One NAD+ to NADH per oxidation. Water and protons buffered, and
cytosolic cofactor access assumed, as in l10_srd5a3.

Optional context. With an FPP and IPP pulse and no supplied polyprenal,
follow polyprenol, polyprenal, dolichal, dolichol, dolichyl phosphate
and DPAGT1 initiation, then lower the DHRSX cohort and watch the first
and last steps fall together. Implemented from the equations and
parse-checked only. No run has exercised this module.
"""
from cellmodel import Quantity, Component, Stock, U
from runs.contributions.l02_dolichol import polyprenol
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_srd5a3 import CarrierStep, dhrsx, polyprenal


class PolyprenolOxidation(CarrierStep):
    source = (
        "R-HSA-9937298, DHRSX Q8N5I4. Measured, PMID 38821050: the "
        "biochemical reconstitution that revised this pathway assigns the "
        "initial polyprenol oxidation to DHRSX, the same enzyme that "
        "later reduces dolichal, with SRD5A3 acting between them. "
        "Inherited from the CarrierStep of l10_srd5a3, which owns the two "
        "steps after this one: the 1/(U U T) dilute coefficient, one T "
        "per step at unit substrate, enzyme and cofactor, 1:1 cofactor "
        "accounting, cytosolic cofactor access and buffered protons. The "
        "cofactor here is the cytosolic NAD+ of l06_ldh4 rather than the "
        "NADPH those reductions spend, which is the direction an "
        "oxidation requires; the paper gives no turnover number, so the "
        "coefficient stays borrowed and the equal per-step scale across "
        "all three carries no claim that the three steps are equally "
        "fast. Not modeled: the chain-length preference of the enzyme, "
        "its membrane topology, and the reverse reduction of polyprenal "
        "back to polyprenol."
    )


# No stock is declared here. The DHRSX cohort and the polyprenal pool
# belong to l10_srd5a3 with its own supply and retirement, the polyprenol
# to l02_dolichol, and the NAD pair to l06_ldh4. The polyprenol is spent
# only here and the enzyme is read as a catalyst and retained, so neither
# needs a new policy.
parts: tuple[Component, ...] = (
    PolyprenolOxidation(enzyme=dhrsx, lipid=polyprenol, product=polyprenal, donor=nad,
                        spent=nadh).named("l10b_dhrsx_polyprenol_oxidation"),
)
start: dict[Stock, Quantity] = {}
