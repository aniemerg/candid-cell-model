"""Which step carries liprin-alpha1's positive effect on LAR: D2 targeting.

Q13136 (PPFIA1, originally LIP.1) on P10586 (PTPRF, LAR). PMID 7796809
(Serra-Pagès et al. 1995, EMBO J 14:2827-2838; immunofluorescence and
binding assays in cultured cells) found that LIP.1 binds the
membrane-distal D2 phosphatase domain of LAR, that the two co-localize
at focal adhesions, decorating the ends nearest the nucleus and absent
from the distal ends, and concluded that LIP.1 appears to localize LAR
to focal adhesions. PMID 9624153 (Serra-Pagès et al. 1998) defines the
liprin family around that contact. The positive sign is therefore a
targeting step, not catalytic activation: nothing in the record
reports a change in LAR's intrinsic phosphatase activity.

Already present, and what is distinct here. l01_ppfia3 clusters LAR
with the liprin-alpha3 paralog, and that module's contact is a
different one: it follows the D1 structure, takes two LAR chains per
scaffold dimer, and tests reciprocal D1 occlusion. The contact built
here is the D2 contact of the original record, one LAR per
liprin-alpha1, and its consequence is localization rather than
occlusion. The two draw on the same surface LAR pool, so they compete,
and the comparison between them is the useful part: one scaffold
withdraws receptors in pairs through D1, the other one at a time
through D2.

What changes for a downstream partner. l02_ptprf has LAR removing the
modeled phosphotyrosine from liganded surface INSR, and l01_ppfia3
restricts that turnover and TRIO recruitment to free receptors. A LAR
chain held on liprin-alpha1 is localized, not free, so it leaves that
route: liganded INSR stays phosphorylated longer, the GLUT4 release
that reads the active fraction sees more active receptor, and less
phosphate is returned to the cytosolic pool. Both partners come back
whole on release, so the effect is a redistribution and not a loss.

What is not claimed. The record's own proposal, that LAR and LIP.1
regulate focal adhesion disassembly, is a proposal and is not
modeled. The focal adhesion itself is not resolved as a site here, so
the complex stands for the localized cohort rather than occupying an
adhesion; the nucleus-proximal and distal ends of an adhesion have no
counterpart in this cell either. Synaptic adhesion is left alone: this
record is about focal adhesions, and the synaptic liprin work belongs
to the l01b_ppfia2_kif1a route for the alpha2 paralog. PMID 16713569,
listed with this relationship, is a yeast two-hybrid network for
ataxia proteins and supports no mechanism for this pair, so nothing is
drawn from it.

Quantities offered and not used. The hepatocyte PPFIA1 abundance of
2.22e4 copies per cell (PMID 35579278) is not converted: no ploidy,
cell volume or active fraction is available to map it to U, and the
scaffold here is a dimer cohort rather than total protein. The PTPRF
half-lives of 29.038 and 36.544 h (PMID 29449567) are not used either:
l02_ptprf already owns the single loss for surface LAR, and its note
says the surface pool is an optional pulse rather than a hepatic
steady state, so adding a second loss would duplicate it. Both are
recorded here so the next author does not have to find them again.

Units and provenance. Measured: the D2 contact, the co-localization at
focal adhesions and its polarity within the adhesion (PMID 7796809);
the family definition (PMID 9624153). Borrowed: 1/(U T) capture and
the 2 T residence of the l01_ppfia3 cluster, so the two scaffolds are
compared on equal encounter terms and a revision there reaches this
one; two uses per T for a shared pool from l09_turnover; the 10 T free
lifetime that l02_ptprf assumes for the surface enzyme. Assumed: one
LAR per liprin-alpha1 dimer, which the single D2 site supports but
which no stoichiometry was measured for; and that the scaffold is
supplied as a preassociated dimer, as l01_ppfia3 assumes for its own.
No affinity, occupancy or adhesion count is taken from any source.

Illustrative comparison, not a prediction. With the surface LAR and
liganded INSR pulse of l02_ptprf, give liprin-alpha1 at 0, 0.5 and 1 U
and compare localized LAR, free LAR, phosphorylated INSR and phosphate
released. Then supply liprin-alpha3 at the same amounts alongside and
compare how the two scaffolds divide one receptor pool, one pair at a
time against two. Implemented and parse-checked only; not exercised in
any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_ptprf import lar
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdhesionTargeting(Component):
    source = (
        "PMID 7796809 gives the D2 contact and the co-localization at "
        "focal adhesions, with no affinity, stoichiometry or rate. "
        "Assume one LAR per liprin-alpha1 dimer, the single D2 site "
        "being the reason, and borrow the l01_ppfia3 capture of "
        "1/(U T) with a 2 T residence so the two scaffolds meet the "
        "receptor on equal terms. The complex stands for the localized "
        "cohort and has no phosphatase route of its own: the record "
        "reports targeting, not a change in activity, so a held chain "
        "simply leaves the free pool that l02_ptprf reads. Both "
        "partners return whole on release."
    )
    scaffold: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=capture * scaffold * enzyme,
                    per_cycle=[spend(1, scaffold), spend(1, enzyme), form(1, localized)],
                    publish_extent=True)
    release = cycle(rate=off * localized,
                    per_cycle=[spend(1, localized), form(1, scaffold), form(1, enzyme)])


dimer = cell.stock(cytosol, "ppfia1_dimer", U)
localized = cell.stock(cytosol, "ppfia1_d2_ptprf", U)
parts: tuple[Component, ...] = (
    # The scaffold is claimed by recruitment and by its own loss, so it takes
    # the one policy of this file. Surface LAR keeps the single policy
    # l01_ppfia3 holds over it and gets no second one here, nor a second
    # supply or loss: l02_ptprf owns both. The localized complex has one claim.
    Access(pool=dimer).named("l12b_ppfia1_dimer_access"),
    AdhesionTargeting(scaffold=dimer, enzyme=lar, localized=localized).named("l12b_ppfia1_lar_d2"),
    synthesis(dimer, 0 * U / T,
              source="No PPFIA1 translation in the cell yet. Optional preassociated dimer "
                     "pulse, matching how l01_ppfia3 supplies its own scaffold; zero unless a "
                     "run sets it, so existing cases are unchanged."),
    degradation(dimer, 0.1 / T,
                source="No measured PPFIA1 half-life. Borrow the 10 T surface lifetime "
                       "l02_ptprf assumes for the partner it holds. Localized scaffold is not "
                       "retired, so the contact protects both partners while it lasts."),
)
# Count one LAR across free, liprin-alpha1-localized and the two chains of
# each l01_ppfia3 cluster, and one liprin-alpha1 dimer across free and
# localized states.
start: dict[Stock, Quantity] = {dimer: 0 * U, localized: 0 * U}
