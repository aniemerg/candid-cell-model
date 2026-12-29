"""OCT4 with SOX2 represses DKK1, the one source of the Wnt antagonist.

Reactome R-HSA-2972977 (release 99, nucleoplasm): POU5F1 (OCT4),
SOX2 and NANOG bind the DKK1 promoter, in the pathway where these
factors repress genes related to differentiation. Event references,
titles checked and used for direction: Boyer et al. 2005 (PMID
16153702), human embryonic stem cells, genome-scale location
analysis, co-occupancy of their targets; Babaie et al. 2007 (PMID
17068183), OCT4 knockdown in a human ES line; Jung et al. 2010 (PLoS
One 5:e10709, PMID 20505756), a data integration approach to mapping
OCT4 regulatory networks in embryonic stem and embryonal carcinoma
cells. Lister et al. 2009 (PMID 19829295) is a methylome survey and
sets nothing here. None gives an element, an occupancy, a fold
change or a rate.

The other side of the same programme. l04_fgf2_oct4 built the
activating arm of these factors, at the FGF2 promoter. This is the
repressing arm, and the event's pathway says so in its title: the
factors bind the promoter and the gene goes down.

DKK1 had no source. The external DKK1 of l02_dkk1 was supplied
independently, as its own note says, while it occupies surface LRP6,
is taken in with Kremen2 and is bound by CKAP4 in l12_ckap4. This
file gives it a gene.

Reused stocks and classes. Free nuclear OCT4 is the pool of l06_oct4
and available SOX2 that of l05_sox2, with their policies in l06_oct4
and l05_sox2; the concerted CompositeBinding of l07_oct4_autoloop
and the secretory route helper of l04_apoa5_ppara are reused
unchanged. Shared ribosomes, SEC61 sites and COPII capacity carry
the chain.

Model, for an optional pluripotent context. Supply 0.001 U of DKK1
promoter equivalents, the background locus weight. Here the vacant
promoter is the productive state, taking the l04_mnt completion
share, and one OCT4 with one SOX2 silences it; all three return on
release. The message decays through the shared route, is translated
at SEC61 and leaves through COPII as external DKK1.

What changes. With the factors present, DKK1 output falls, so more
surface LRP6 stays unoccupied and available for Wnt binding, less
LRP6 is taken in with Kremen2, and CKAP4 has less ligand. With the
factors absent the promoter is productive and the antagonist
accumulates. Since the same two factors drive FGF2 in l04_fgf2_oct4
and their own POU5F1 element in l07_oct4_autoloop, a pluripotent
nucleus raises FGF2 and lowers DKK1 from one shared pair, and the
three elements compete for it. Sum vacant and silenced for the
promoter.

Assumed. One OCT4 and one SOX2 per promoter with the 1/(U² T)
concerted capture and 2 T residence of l07_oct4_autoloop; the
co-occupancy is measured, the rates are not. Treating the occupied
promoter as wholly silent is an upper bound on a repression the
sources report without a figure. NANOG, the third member, has no
stock and the pair stands for the trio, unknown rather than zero.
Signal peptide removal, folding and glycosylation are inside the
SEC61 transit, as for the other secreted cargo. Implemented without
a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l06_oct4 as pou, transcription as tx, translation as tr
from runs.contributions.l02_dkk1 import ligand
from runs.contributions.l04_apoa5_ppara import secretory_route
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_sox2 import free as sox2
from runs.contributions.l07_oct4_autoloop import CompositeBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Dkk1Silencing(CompositeBinding):
    source = (
        "R-HSA-2972977; PMIDs 16153702, 17068183 and 20505756: the core "
        "factors co-occupy differentiation genes and this pathway is "
        "their repressing arm. One OCT4 and one SOX2 per promoter. "
        "Borrow the 1/(U² T) concerted capture and 2 T residence of "
        "l07_oct4_autoloop. No measured affinity."
    )


class Dkk1Output(MNTTemplate):
    source = (
        "Direction only, from the pathway's own reading: the bound "
        "promoter is repressed. The vacant promoter takes the l04_mnt "
        "completion share and the silenced one writes nothing, an upper "
        "bound."
    )


vacant, silenced = nuclear_states = tuple(cell.stock(nucleus, key, U) for key in (
    "dkk1_promoter", "dkk1_promoter_oct4_sox2",
))
message, inactive = cytosolic_states = tuple(cell.stock(cytosol, key, U) for key in (
    "dkk1_mrna", "dkk1_inactive_mrna",
))
_route, _amounts = secretory_route("dkk1", message, ligand)
# Free OCT4 and available SOX2 keep their one policy each in l06_oct4
# and l05_sox2, and external DKK1 is only added to here. Every stock
# declared here is drawn by one component.
parts: tuple[Component, ...] = (
    Dkk1Silencing(first=pou.oct4, second=sox2, vacant=vacant, bound=silenced, opened=ac.opened,
                  closed=ac.closed).named("l04_dkk1_oct4_sox2_binding"),
    Dkk1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=vacant, message=message).named("l04_dkk1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_dkk1_message_decay"),
    *_route,
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, silenced: 0 * U, **{s: 0 * U for s in cytosolic_states}, **_amounts,
}
