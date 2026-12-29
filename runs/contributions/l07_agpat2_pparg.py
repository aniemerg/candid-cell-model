"""AGPAT2 from a PPARG:RXRA element with ASCOM, acylating LPA to PA.

R-HSA-9859084 puts AGPAT2 among the PPARG target genes stimulated by
the PPARG:RXRA:MLL4,(MLL3)-ASCOM complex, citing PMID 18697866 and
listing ASH2L, DPY30, KDM6A, MED1 and MED10 as regulators without
stoichiometry.

Measured, human, correlation only. Yao-Borengasser 2008 (PMID
18697866, J Clin Endocrinol Metab, subcutaneous adipose and vastus
lateralis of 86
nondiabetic subjects, then 10 weeks of pioglitazone or metformin in
impaired glucose tolerance) reports AGPAT2 among the PPARgamma
responsive genes whose adipose expression correlated positively with
PPARgamma, and that pioglitazone but not metformin raised the lead
gene. The only magnitude in it, a twofold rise in mRNA and protein,
is for SCD1, not for AGPAT2, so no fold change is taken here and no
PPRE position is claimed. The promoter element is therefore a
hypothesis in the shape Reactome asserts, supported by direction and
by responsiveness to a PPARgamma agonist, not by a mapped site. That
is weaker evidence than the PPRE of the ADIPOQ element in
l07_adipoq_pparg, and it is the first thing to revisit.

Measured, human, for the reaction. Agarwal 2010 (PMID 20363836, J
Lipid Res) states that the conversion of lysophosphatidic acid to
phosphatidic acid is carried out by microsomal AGPATs specific for
acylating LPA at the sn-2 position, and that mutations in AGPAT2
cause near complete loss of adipose tissue in humans. That necessity
in adipose is why the adipocyte context, and no other, carries this
cohort. Substrate detail comes from PMID 19318427 (already used by
l03_gpat3): oleoyl-CoA with 1-oleoyl glycerol-3-phosphate in human
HEK293 lysates. Its apparent Vmax in nmol/min/mg lysate still cannot
set a per-enzyme rate in U and T.

Borrowed. PMID 24368734 places MLL4 with partial MLL3 redundancy at
PPARgamma-bound enhancers, as in l07_kmt2d and l07_kmt2c.

Reuse rather than rebuild. Call the PPARgamma target factory of
l04_acsl1_pparg with the AGPAT2 label, so the element, the
PPARgamma2:RXRalpha occupancy of l04_pparg_rxra, the one held KMT2D
or KMT2C WRAD complex standing for the ASCOM core, the single
productive state, the message and its decay all keep the ACSL1 form
and rates: 0.001 U element weight, 1/(U T) entry and 0.5/T escape for
the pair, 1/(U T) capture and 0.5/T release for one assembled
complex, and the MNT completion weight per element holding ASCOM.
NCOA6, PAXIP1, KDM6A and the Mediator subunits stay implicit and
permissive there. Take the acylation from the same OleoylLPAAcylation
class AGPAT1 uses in l07_chrebp_agpat1, so the two isoforms differ
only in their cohort and regulation, which is the partial redundancy
the family is known for. Assume 20 T for the active enzyme, matching
AGPAT1 and AGPAT4.

What another component sees. The element draws the one
PPARgamma2:RXRalpha pair, so AGPAT2 competes with the ADIPOQ and
ACSL1 elements and the ELOVL3 cohort of l10_pparg for that pair and
for the RXRalpha pool of l10_fxr_p160, and it holds one assembled
KMT2D or KMT2C complex away from enhancer H3K4 methylation. The
message draws the shared ribosome pool. The enzyme itself then draws
the 1-oleoyl LPA of l03_gpat3, shared with GPAT3 acylation, AGPAT1
and EPHX2 hydrolysis under the mobilization ceiling of l05_ephx2, and
the oleoyl-CoA of l06_scd5, shared under the ceiling of l01_lpeat2.
Its dioleoyl PA joins the pool LPIN2 and LPIN3 turn into
diacylglycerol for CEPT1, so a PPARgamma2 pulse now reaches
glycerolipid output. Each transfer spends one oleoyl-CoA and one LPA,
forms one PA and releases one CoA, and returns the enzyme.

Conditional on an adipocyte context: PPARgamma2 supply, free KMT2D
and free KMT2C are optional pulses in their owners, so the branch is
silent in the generic baseline. Compare a PPARgamma2 pulse at low and
high assembled KMT2D, and follow the message, active AGPAT2, PA and
DAG, and the LPA, oleoyl-CoA, pair and WRAD complexes the other
consumers lose. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions import l03_gpat3 as g, l04_acsl1_pparg as ascom, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Agpat2Transfer(g.OleoylLPAAcylation):
    source = (
        "PMIDs 20363836 and 19318427. Borrow the GPAT3 encounter of "
        "1/(U**2 T) unchanged, as AGPAT1 does in l07_chrebp_agpat1, so "
        "the isoforms are compared at equal chemistry. One incoming and "
        "one resident C18:1 in each PA, one CoA released, catalyst kept."
    )


# Element, pair occupancy, held ASCOM core, both outputs, the message,
# its decay and the one policy on the occupied element come from the
# ACSL1 factory with the AGPAT2 label.
promoter, amounts, message = ascom.ascom_message("agpat2")
engaged = cell.stock(cytosol, "agpat2_ribosomes", U)
active = cell.stock(cytosol, "er_active_agpat2", U)
# The message is drawn only by its decay and the active enzyme only by
# its loss, so neither needs a policy. The 1-oleoyl LPA policy is the
# class-level share in l05_ephx2 and the oleoyl-CoA policy the one in
# l01_lpeat2; PA and CoA are only formed here.
parts: tuple[Component, ...] = (
    *promoter,
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=active).named("l07_translate_agpat2"),
    pt.degradation(active, 0.05 / T,
                   source="Match the AGPAT1 and AGPAT4 effective lifetime of 20 T."),
    Agpat2Transfer(active=active, donor=g.oleoyl, acceptor=g.lpa, product=g.pa,
                   released=g.coa).named("l07_agpat2_transfer"),
)
# No ribosomes engaged and no enzyme in the membrane at the start.
start: dict[Stock, Quantity] = {**amounts, engaged: 0 * U, active: 0 * U}
