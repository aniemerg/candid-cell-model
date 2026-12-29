"""SYN2 tethers terminal vesicles to the same actin the SYN1 tether uses.

Q92777 (UniProtKB 2026_04) SYN2, synapsin-2: synapse; function lead
"neuronal phosphoprotein that coats synaptic vesicles, binds to the
cytoskeleton, and is believed to function in the regulation of
neurotransmitter release"; GO:0030672 is_active_in synaptic vesicle
membrane (IBA); GO:0007268 involved_in chemical synaptic transmission
(TAS, PMID:8964517); entry reference PMID:23406870. The two GO lines are
an ancestral inference and a traceable author statement, so neither is
used for a rate or for a site; what is used is the function lead's two
contacts, the vesicle coat and the cytoskeleton, which are the two the
existing tether already represents for the other isoform.

Already present, and what this adds. l01_syn1_anchor defines
SynapsinTether: one mobile synapsin, one polymer unit and one delivered
VAMP2 carrier make one reserve tether, and release returns all three. It
is written for SYN1, whose free form also bundles two filament segments in
l01_syn1 and is taken out of both jobs when ERK marks it. SYN2 is the
isoform that was missing. It is added by reusing that tether rather than
by writing a second one, so the two isoforms differ only in amount.

Which subunit is limiting, and what another component sees. Three pools
are shared and finite: the terminal VAMP2 carriers of l12_kif1a, which
carry the one access policy l01_syn1_anchor declares for them, the
filament cohort of runs.contributions.destinations, and the actin that
SYN1 bundling also spends. Every carrier SYN2 tethers is one that is not
available for the SNAP25 assembly step or for the SYN1 tether, and every
polymer unit it holds is one fewer for a SYN1 bundle. Release returns each
partner whole, so a fall in SYN2 hands the carriers and the actin back
rather than destroying them. SYN2 is counted across its free pool and its
reserve tethers; one tether counts one SYN2, one VAMP2 equivalent and one
polymer unit, as the SYN1 tether counts them.

Context and limits. The route is off at zero supply, as the SYN1 anchor
and bundling routes are, so the default run is unchanged and the terminal
cohort has to be supplied for anything to happen here. VAMP2 traces vesicle
material without a contact or a copy number per vesicle, which the tether
module states and this inherits. No marked SYN2 state is added: the ERK
multisite marking in l01_syn1 was built for the SYN1 sites and the
conserved domain-A site is phosphorylated by other kinases in this cell
(l01_camk1_syn1 writes the SYN1 one), so leaving SYN2 unmarked records a
missing step rather than asserting that SYN2 is not phosphorylated. No
bundling route is added either, for the same reason: the record above
reports cytoskeleton binding without the two-segment pairing geometry that
l01_syn1 borrowed for SYN1.

Units and provenance. Measured: nothing new; no affinity, copy number or
half-life for SYN2 is available in this cell or in the hepatocyte tables in
shared-cell/evidence, which cover a cell type that does not express it.
Borrowed: the 1/(U^2 T) capture and 0.5/T release of SynapsinTether
unchanged, so a revision there reaches both isoforms, and the 20 T free
lifetime l01_syn1 assumes for its optional neuronal pool. Assumed: the
effective supply and loss below, and one SYN2 per tether.

Illustrative comparison, not a prediction. With the terminal carrier
cohort and the filament cohort supplied, raise SYN2 supply from zero at
fixed SYN1 and compare the two reserve stocks, the free carriers left for
SNAP25 assembly and the SYN1 actin bundles. Implemented and parse-checked
only; not imported, compiled or exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.destinations import filament
from runs.contributions.l01_syn1_anchor import SynapsinTether
from runs.contributions.l08_vglut1 import vesicle
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kif1a import terminal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Syn2Tether(SynapsinTether):
    source = (
        "Q92777 function lead gives the vesicle coat and the cytoskeleton "
        "contact; GO:0030672 (IBA) and GO:0007268 (TAS, PMID:8964517) add "
        "no site, rate or stoichiometry. Keep the inherited 1/(U^2 T) "
        "capture and 0.5/T release of the SYN1 tether so that adding this "
        "isoform tests competition for the finite carriers and actin and "
        "not an invented affinity difference. One SYN2, one VAMP2 "
        "equivalent and one polymer unit per tether, all returned on "
        "release, and no change to vesicle lumen content."
    )


mobile = cell.stock(cytosol, "mobile_syn2", U)
reserve = cell.stock(vesicle, "syn2_actb_vamp2_reserve", U)
# Owned here: the free SYN2 cohort, its one supply, its one loss and its one
# access policy, which it needs because the tether and the loss both spend
# it. The terminal carriers keep the policy l01_syn1_anchor declares, the
# filament cohort keeps its owner's, and neither gets a second policy,
# supply or loss here.
parts: tuple[Component, ...] = (
    Syn2Tether(mobile=mobile, actin=filament, carrier=terminal,
               reserve=reserve).named("l12_syn2_reserve_tether"),
    Access(pool=mobile).named("l12_mobile_syn2_access"),
    synthesis(mobile, 0 * U / T, source="Optional neuronal SYN2 supply, raised by the comparison."),
    degradation(mobile, 0.05 / T, source="Borrowed 20 T free lifetime, as l01_syn1 assumes."),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, reserve: 0 * U}
