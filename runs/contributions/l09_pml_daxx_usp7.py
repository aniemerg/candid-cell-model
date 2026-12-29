"""R-HSA-6807126. PML and DAXX hold USP7 away from nuclear PTEN.

PMID 18716620 (Song et al. 2008, abstract read, human cells and prostate
cancer samples): PML opposes the activity of HAUSP, that is USP7, towards
PTEN through a mechanism involving DAXX; HAUSP is overexpressed in human
prostate cancer and goes with PTEN nuclear exclusion. The authors read
this as a PML-DAXX-HAUSP network that sets PTEN deubiquitination and
trafficking.

l09_usp7 carries the USP7 arm already: mobile USP7 binds nuclear
monoubiquitinated PTEN and its release returns unmodified PTEN straight to
the cytosolic pool that l05_frk uses on PIP3, with export lumped into the
cleavage, which is this Reactome reaction. What was missing is what opposes
it. Nothing held USP7 back, so nuclear PTEN left as fast as the enzyme
found it.

Here a PML site takes one free DAXX from the nuclear pool of l09_spop, the
pool l07_daxx also draws on for H3.3 and H4 deposition, and the resulting
unit then holds one mobile USP7. Both contacts are reversible.

How the amount available changes. Held USP7 is withheld from all five of
its clients at once, so less nuclear PTEN is deubiquitinated and exported,
which is the nuclear retention the paper describes, and MDM2, MDM4, p53 and
FOXO4 editing slow with it. Free DAXX is the other partner that becomes
limiting: every PML unit formed is DAXX that is not handing H3.3-H4 to
chromatin in l07_daxx, and SPOP clients draw on the same pool. Released
partners: USP7 returns to its mobile pool when the contact breaks, and
DAXX returns when the unit comes apart, so nothing is consumed and no
ubiquitin or energy is spent.

Represented as sequestration. The paper shows opposition, not a mechanism:
direct inhibition of a still-bound enzyme would fit its data as well, and
would differ here by leaving USP7 counted as free. Nuclear body assembly,
PML SUMOylation, which l05_senp5 and l07_satb1 touch from other angles, and
any PTEN-specific selectivity in the opposition are not resolved.

The PML sites start at zero, as do USP7 and the tagged clients, so the
default cell is unchanged. Supply sites with a USP7 pulse and compare
nuclear monoUb-PTEN, cytosolic PTEN, PIP3 and H3.3 deposition. Count a
held unit as one PML site, one DAXX and, in the last state, one USP7.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_spop import client as daxx
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_usp7 import active as usp7
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus


class BodyAssembly(InhibitorBinding):
    source = (
        "PMID 18716620 for the DAXX requirement; no rate or affinity is "
        "reported. Borrow the l12_tgfb1i1 contact used across this cell, "
        "1/(U T) at unit partner and 2 T residence, and assume one DAXX per "
        "site. The site stands for whatever PML presents, since neither the "
        "stoichiometry nor the SUMO dependence is resolved here."
    )


class EnzymeSequestration(InhibitorBinding):
    source = (
        "PMID 18716620 for the opposition. Same borrowed contact, one USP7 "
        "per unit, with the enzyme withheld from every client while held. "
        "Equal residence for this contact and the assembly step is assumed."
    )


sites, unit, held = states = tuple(cell.stock(nucleus, key, U) for key in (
    "pml_body_sites", "pml_daxx_unit", "pml_daxx_usp7",
))
# Free DAXX keeps its policy in l07_daxx and mobile USP7 its own in l09_usp7.
parts: tuple[Component, ...] = (
    BodyAssembly(inhibitor=daxx, partner=sites, bound=unit).named("l09_pml_daxx_assembly"),
    EnzymeSequestration(inhibitor=usp7, partner=unit, bound=held).named("l09_pml_daxx_usp7"),
    Access(pool=unit).named("l09_pml_daxx_unit_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
